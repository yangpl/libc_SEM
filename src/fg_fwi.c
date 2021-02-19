/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include <mpi.h>
#include "cstd.h"
#include "sem2d.h"
#include "mpi_info.h"

acqui_t *acqui;
pbdir_t *pbdir;
fwi_t *fwi;

void fg_fwi_init(acqui_t *acqui_, pbdir_t *pbdir_, fwi_t *fwi_)
{
  acqui = acqui_;
  pbdir = pbdir_;
  fwi = fwi_;
  
  if(!getparint("nc", &pbdir->nc)) pbdir->nc = NINT(log(pbdir->nt)/log(2.));
  //number of checkpoints,default = optimal value
  if(!getparint("dr", &pbdir->dr)) pbdir->dr = 8;//decimation ratio from CFL to Nyquist
  if(pbdir->nt%pbdir->dr != 0) err("nt must be a multiple of dr!");

  pbdir->cpit = alloc1int(pbdir->nc);
  pbdir->valence = alloc2float(pbdir->ng1, pbdir->ng2);
  mesh_valence_init(pbdir);
  if(pbdir->idat_vz == 1) {
    pbdir->dobs_vz = alloc2float(pbdir->nt, acqui->nrec);
    pbdir->dcal_vz = alloc2float(pbdir->nt, acqui->nrec);
    pbdir->dres_vz = alloc2float(pbdir->nt, acqui->nrec);
    memset(pbdir->dobs_vz[0],0,pbdir->nt*acqui->nrec*sizeof(float));
    memset(pbdir->dcal_vz[0],0,pbdir->nt*acqui->nrec*sizeof(float));
    memset(pbdir->dres_vz[0],0,pbdir->nt*acqui->nrec*sizeof(float));
  }
  if(pbdir->idat_vx == 1) {
    pbdir->dobs_vx = alloc2float(pbdir->nt, acqui->nrec);
    pbdir->dcal_vx = alloc2float(pbdir->nt, acqui->nrec);
    pbdir->dres_vx = alloc2float(pbdir->nt, acqui->nrec);
    memset(pbdir->dobs_vx[0],0,pbdir->nt*acqui->nrec*sizeof(float));
    memset(pbdir->dcal_vx[0],0,pbdir->nt*acqui->nrec*sizeof(float));
    memset(pbdir->dres_vx[0],0,pbdir->nt*acqui->nrec*sizeof(float));
  }

  read_data(pbdir);//read observed data
  setup_data_weight(acqui, pbdir);

}

void fg_fwi_close()
{
  free1int(pbdir->cpit);
  free2float(pbdir->valence);

  if(pbdir->idat_vz == 1) {
    free2float(pbdir->dobs_vz);
    free2float(pbdir->dcal_vz);
    free2float(pbdir->dres_vz);
  }
  if(pbdir->idat_vx == 1) {
    free2float(pbdir->dobs_vx);
    free2float(pbdir->dcal_vx);
    free2float(pbdir->dres_vx);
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
      log_exp_scaling(2, pbdir->ng12, x+offset, &pbdir->rho[0][0]);
      offset += pbdir->ng12;
    } else if(fwi->idxpar[i] == 1) {//parameter index=1, vp
      log_exp_scaling(2, pbdir->ng12, x+offset, &pbdir->vp[0][0]);
      offset += pbdir->ng12;
    } else if(fwi->idxpar[i] == 2) {//parameter index=2, vs
      log_exp_scaling(2, pbdir->ng12, x+offset, &pbdir->vs[0][0]);
      offset += pbdir->ng12;
    }
  }
    
  grho = alloc2float(pbdir->ng1, pbdir->ng2);
  gc11 = alloc2float(pbdir->ng1, pbdir->ng2);
  gc13 = alloc2float(pbdir->ng1, pbdir->ng2);
  gc33 = alloc2float(pbdir->ng1, pbdir->ng2);
  gc55 = alloc2float(pbdir->ng1, pbdir->ng2);
  gvp = alloc2float(pbdir->ng1, pbdir->ng2);
  gvs = alloc2float(pbdir->ng1, pbdir->ng2);
  memset(grho[0], 0, pbdir->ng12*sizeof(float));
  memset(gc11[0], 0, pbdir->ng12*sizeof(float));
  memset(gc13[0], 0, pbdir->ng12*sizeof(float));
  memset(gc33[0], 0, pbdir->ng12*sizeof(float));
  memset(gc55[0], 0, pbdir->ng12*sizeof(float));
  memset(gvp[0], 0, pbdir->ng12*sizeof(float));
  memset(gvs[0], 0, pbdir->ng12*sizeof(float));

  setup_rho_cij(pbdir);
  examine_dt_dx(pbdir);
  mass_matrix_init(pbdir);
  mass_matrix_abc(pbdir);
  mass_matrix_inverse(pbdir);
  adj = 1;
  timestepping_init(pbdir, adj);
  computing_box_init(acqui, pbdir, adj);
  adj = 0;
  timestepping_init(pbdir, adj);
  computing_box_init(acqui, pbdir, adj);

  //Part I: Forward simulation
  checkpoint_init(pbdir);
  cp_binomial_redistribute(pbdir->cpit, pbdir->nt/pbdir->dr, pbdir->nc);
  //for(it=0; it<pbdir->nc; it++) printf("%d\n", pbdir->cpit[it]*pbdir->dr);
  steps = 0; ic = 0;
  for(it = 0; it<pbdir->nt; it++){
    if(iproc == 0 && it%50 == 0) printf("it-----%d\n", it);

    timestepping_prediction(pbdir, it, adj);
    timestepping_resolution(pbdir, it, adj);
    add_source(pbdir, it);
    apply_abc(pbdir, adj);
    timestepping_correction(pbdir, it, adj);

    /*
    if(iproc == 0 && it == 500){
      mesh_proj(pbdir, 0, pbdir->fdrho, pbdir->fwd_uz);
      fp = fopen("uz_new.bin","wb");
      fwrite(pbdir->fdrho[0], pbdir->n12*sizeof(float),1,fp);
      fclose(fp);
      mesh_proj(pbdir, 0, pbdir->fdrho, pbdir->fwd_ux);
      fp = fopen("ux_new.bin","wb");
      fwrite(pbdir->fdrho[0], pbdir->n12*sizeof(float),1,fp);
      fclose(fp);
      fflush(stdout);
      //save_wavefield("uzux.txt",wfwd->uz,wfwd->ux,coord,xi,ng1,ng2,ne1,ne2,N);
    }
    */
    extract_wavefield(pbdir, it);
    if(it == pbdir->cpit[ic]*pbdir->dr) {//it is a checkpoint, store wavefield
      //printf("cp[%d] = %d\n",ic,it);
      checkpoint_transfer(pbdir, 0, ic); //c2w = false
      ic++;//update counter ic
    }
    steps++;
  }

  fcost_dat = fwi_adjoint_source(acqui, pbdir);
  MPI_Allreduce(&fcost_dat,&fcost,1,MPI_FLOAT,MPI_SUM,MPI_COMM_WORLD);//sum over all shots
    
  //Part II: Adjoint simulation + gradient integration
  for(it = pbdir->nt-2; it >= 0; it--){
    if(iproc == 0 && it%50 == 0) printf("it-----%d\n", it);

    //---------------1. adjoint simulation----------------------
    adj = 1;
    timestepping_prediction(pbdir, it, adj);
    timestepping_resolution(pbdir, it, adj);
    add_adjoint_source(acqui, pbdir, it);
    apply_abc(pbdir, adj);
    timestepping_correction(pbdir, it, adj);

    if(it%pbdir->dr == 0){
      //------------------------------------------------------------
      //2. reconstruct forward wavefield using binomial checkpointing
      //first, find the closest checkpoint prior to current time step it
      ic = pbdir->nc-1;
      while(ic >= 0 && it<pbdir->cpit[ic]*pbdir->dr) ic--;//then it >= cpit[ic]*dr

      checkpoint_transfer(pbdir, 1, ic);//c2w = true
      if(it>pbdir->cpit[ic]*pbdir->dr){//step it is not checkpoint
  	//redistribute idle checkpoint between cpit[ic] and it
  	l = it/pbdir->dr-pbdir->cpit[ic]+1;
  	c = pbdir->nc-ic;
  	if(l>2 && c>1){
  	  offset = pbdir->cpit[ic];
  	  cp_binomial_redistribute(pbdir->cpit+ic,l,c);
  	  for(i = 0; i<c; i++) pbdir->cpit[i+ic] += offset; //printf("cp[%d] = %d\n",i+ic,cpit[i+ic]);
  	}
  	for(i = 1,itt = pbdir->cpit[ic]*pbdir->dr+1; itt <= it; itt++){
  	  //forward modeling
	  adj = 0;
	  timestepping_prediction(pbdir, it, adj);
	  timestepping_resolution(pbdir, it, adj);
	  add_source(pbdir, it);
	  apply_abc(pbdir, adj);
	  timestepping_correction(pbdir, it, adj);

  	  //store (nc-ic) snapshots into the idle checkpoints on the fly, may be used later
  	  while(ic+i<pbdir->nc &&itt == pbdir->cpit[ic+i]*pbdir->dr){//store wavefield into checkpoint
  	    checkpoint_transfer(pbdir, 0, ic+i);//c2w = false
  	    i++;
  	  }
  	  steps++;
  	}//forward wavefield at step it is available now

  	//---------------------------------------------------------------
  	//3. build gradient w.r.t. rho and cij at Nyquist step
  	build_gradient_rho(acqui, pbdir, grho, it);
  	build_gradient_cij(acqui, pbdir, gc11, gc13, gc33, gc55,it);
      }
    }
  }
  //printf("steps to recompute incident field = %d\n",steps);
  checkpoint_close(pbdir);
  adj = 0;
  timestepping_close(pbdir, adj);
  computing_box_close(acqui, adj);
  adj = 1;
  timestepping_close(pbdir, adj);
  computing_box_close(acqui, adj);
  
  //multiply the scaling with dr, dt and valence at each SEM grid point
  scale_gradient(pbdir,pbdir->valence,grho,gc11,gc13,gc33,gc55);
  //convert gradient w.r.t. rho + cij to other parameterization using chain rule
  convert_gradient(grho,gc11,gc13,gc33,gc55,gvp,gvs);

  MPI_Allreduce(grho[0], gc11[0], pbdir->ng12, MPI_FLOAT, MPI_SUM, MPI_COMM_WORLD);
  memcpy(grho[0], gc11[0], pbdir->ng12*sizeof(float));
  MPI_Allreduce(gvp[0], gc33[0], pbdir->ng12, MPI_FLOAT, MPI_SUM, MPI_COMM_WORLD);
  memcpy(gvp[0], gc33[0], pbdir->ng12*sizeof(float));
  MPI_Allreduce(gvs[0], gc55[0], pbdir->ng12, MPI_FLOAT, MPI_SUM, MPI_COMM_WORLD);
  memcpy(gvs[0], gc55[0], pbdir->ng12*sizeof(float));
  ierr = MPI_Barrier(MPI_COMM_WORLD);

  if(iproc==0){
    fp = fopen("grho.bin","wb");
    fwrite(grho[0],pbdir->ng12*sizeof(float),1,fp);
    fclose(fp);
    fp = fopen("gvp.bin","wb");
    fwrite(gvp[0],pbdir->ng12*sizeof(float),1,fp);
    fclose(fp);
    fp = fopen("gvs.bin","wb");
    fwrite(gvs[0],pbdir->ng12*sizeof(float),1,fp);
    fclose(fp);
  }


  //scale to dimensionless parameters
  for(i2=0; i2<pbdir->ng2; i2++){
    for(i1=0; i1<pbdir->ng1; i1++){
      grho[i2][i1] *= pbdir->rho[i2][i1];
      gvp[i2][i1] *= pbdir->vp[i2][i1];
      gvs[i2][i1] *= pbdir->vs[i2][i1];
    }
  }
  //copy the estimated gradient into gradient vector for optimization
  for(i = 0,offset = 0; i<fwi->npar; i++){
    if(fwi->idxpar[i] == 0) {
      memcpy(g+offset, grho[0], pbdir->ng12*sizeof(float));
      offset += pbdir->ng12;
    } else if(fwi->idxpar[i] == 1) {
      memcpy(g+offset, gvp[0], pbdir->ng12*sizeof(float));
      offset += pbdir->ng12;
    } else if(fwi->idxpar[i] == 2) {
      memcpy(g+offset, gvs[0], pbdir->ng12*sizeof(float));
      offset += pbdir->ng12;
    }
  }

  if(pbdir->mode == 1 && !alphainit){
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
    for(i2=0; i2<pbdir->ng2; i2++){
      ie2 = i2/pbdir->N;
      igll2 = i2%pbdir->N;
      if(i2 == pbdir->ng2-1){ ie2 = pbdir->ne2-1; igll2 = pbdir->N; }
      wx = 0.5*(pbdir->xi[igll2]+1.);

      for(i1=0; i1<pbdir->ng1; i1++){
	ie1 = i1/pbdir->N;
	igll1 = i1%pbdir->N;
	if(i1 == pbdir->ng1-1){ ie1 = pbdir->ne1-1; igll1 = pbdir->N; }
	wz = 0.5*(pbdir->xi[igll1]+1.);

	z0 = pbdir->coord[ie2][ie1][0][0]; 
	z1 = pbdir->coord[ie2][ie1][1][0]; 
	z2 = pbdir->coord[ie2][ie1][2][0]; 
	z3 = pbdir->coord[ie2][ie1][3][0]; 
	/* x0 = pbdir->coord[ie2][ie1][0][1];  */
	/* x1 = pbdir->coord[ie2][ie1][1][1];  */
	/* x2 = pbdir->coord[ie2][ie1][2][1];  */
	/* x3 = pbdir->coord[ie2][ie1][3][1];  */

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
  if(iproc==0 && pbdir->mode!=1){
    FILE *fp=fopen("gradient_rho_preco","wb");
    fwrite(x, pbdir->ng12*sizeof(float), 1, fp);
    fclose(fp);

    fp=fopen("gradient_vp_preco","wb");
    fwrite(x+pbdir->ng12, pbdir->ng12*sizeof(float), 1, fp);
    fclose(fp);

    fp=fopen("gradient_vs_preco","wb");
    fwrite(x+2*pbdir->ng12, pbdir->ng12*sizeof(float), 1, fp);
    fclose(fp);

  }
}
