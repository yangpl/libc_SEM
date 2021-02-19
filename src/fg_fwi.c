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
  printf("ok\n");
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
  printf("ok\n");

  read_data(pbdir);//read observed data
  printf("ok\n");
  setup_data_weight();

  printf("ok\n");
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
  int adj, it,ic,itt,l,c,offset,i,steps;
  float s1,s2, fcost, fcost_dat;
  float **grho,**gc11,**gc13,**gc33,**gc55,**gvp,**gvs;
  FILE *fp;

  static float alpha = 1.;//scaling factor for FWI objective function
  static int alphainit = false;//alpha initialized or not 

  //switch from dimensionless to physical variables
  //parameter_scaling(false, x, n);
  for(i = 0,offset = 0; i<fwi->npar; i++){
    if(fwi->invpar[i] == 0) {
      memcpy(pbdir->rho[0], x+offset, pbdir->ng12*sizeof(float));
      offset += pbdir->ng12;
    } else if(fwi->invpar[i] == 1) {
      memcpy(pbdir->vp[0], x+offset, pbdir->ng12*sizeof(float));
      offset += pbdir->ng12;
    } else if(fwi->invpar[i] == 2) {
      memcpy(pbdir->vs[0], x+offset, pbdir->ng12*sizeof(float));
      offset += pbdir->ng12;
    }
  }

  grho = alloc2float(pbdir->ng1,pbdir->ng2);
  gc11 = alloc2float(pbdir->ng1,pbdir->ng2);
  gc13 = alloc2float(pbdir->ng1,pbdir->ng2);
  gc33 = alloc2float(pbdir->ng1,pbdir->ng2);
  gc55 = alloc2float(pbdir->ng1,pbdir->ng2);
  gvp = alloc2float(pbdir->ng1,pbdir->ng2);
  gvs = alloc2float(pbdir->ng1,pbdir->ng2);
  memset(grho[0],0,pbdir->ng12*sizeof(float));
  memset(gc11[0],0,pbdir->ng12*sizeof(float));
  memset(gc13[0],0,pbdir->ng12*sizeof(float));
  memset(gc33[0],0,pbdir->ng12*sizeof(float));
  memset(gc55[0],0,pbdir->ng12*sizeof(float));
  memset(gvp[0],0,pbdir->ng12*sizeof(float));
  memset(gvs[0],0,pbdir->ng12*sizeof(float));

  adj = 0;
  timestepping_init(pbdir, adj);
  computing_box_init(acqui, pbdir, adj);
  adj = 1;
  timestepping_init(pbdir, adj);
  computing_box_init(acqui, pbdir, adj);

  setup_rho_cij(pbdir);
  examine_dt_dx(pbdir);
  mass_matrix_init(pbdir);
  mass_matrix_abc(pbdir);
  mass_matrix_inverse(pbdir);

  //Part I: Forward simulation
  checkpoint_init(pbdir);
  cp_binomial_redistribute(pbdir->cpit, pbdir->nt/pbdir->dr, pbdir->nc);
  adj = 0; steps = 0; ic = 0;
  for(it = 0; it<pbdir->nt; it++){
    if(iproc == 0 && it%50 == 0) printf("it-----%d\n", it);

    timestepping_prediction(pbdir, it, adj);
    timestepping_resolution(pbdir, it, adj);
    add_source(pbdir, it);
    apply_abc(pbdir, adj);
    timestepping_correction(pbdir, it, adj);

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

      checkpoint_transfer(pbdir, 1,ic);//c2w = true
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
  MPI_Barrier(MPI_COMM_WORLD);

  //++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  //scale to dimensionless parameters
  //parameter_scaling(false, x, n);

  //copy the estimated gradient into gradient vector for optimization
  for(i = 0,offset = 0; i<fwi->npar; i++){
    if(fwi->invpar[i] == 0) {
      memcpy(g+offset, grho[0], pbdir->ng12*sizeof(float));
      offset += pbdir->ng12;
    } else if(fwi->invpar[i] == 1) {
      memcpy(g+offset, gvp[0], pbdir->ng12*sizeof(float));
      offset += pbdir->ng12;
    } else if(fwi->invpar[i] == 2) {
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

  free2float(grho);
  free2float(gc11);
  free2float(gc13);
  free2float(gc33);
  free2float(gc55);
  free2float(gvp);
  free2float(gvs);

  return fcost;
}
