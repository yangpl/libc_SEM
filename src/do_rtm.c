/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include <mpi.h>
#include "cstd.h"
#include "sem2d.h"

void do_rtm(pbdir_t *pbdir, acqui_t *acqui)
/*< perform reverse time migration (RTM) >*/
{
    /* int it,ic,itt,l,c,shift,i,steps,i1,i2; */
    /* float vpmax, **image; */
    /* FILE *fp; */

    /* freesurf = 0; //no free surface for RTM */

    /* wfwd = alloc1(1,sizeof(wave_t)); */
    /* wadj = alloc1(1,sizeof(wave_t)); */
    /* dobs = alloc1(1,sizeof(data_t)); */
    /* dcal = alloc1(1,sizeof(data_t)); */
    /* dres = alloc1(1,sizeof(data_t)); */
    /* if(idat_vz == 1) { */
    /* 	dobs->dvz = alloc2float(nt, acqui->nrec); */
    /* 	dcal->dvz = alloc2float(nt, acqui->nrec); */
    /* 	dres->dvz = alloc2float(nt, acqui->nrec); */
    /* 	memset(dobs->dvz[0],0,nt*acqui->nrec*sizeof(float)); */
    /* 	memset(dcal->dvz[0],0,nt*acqui->nrec*sizeof(float)); */
    /* 	memset(dres->dvz[0],0,nt*acqui->nrec*sizeof(float)); */
    /* } */
    /* if(idat_vx == 1) { */
    /* 	dobs->dvx = alloc2float(nt, acqui->nrec); */
    /* 	dcal->dvx = alloc2float(nt, acqui->nrec); */
    /* 	dres->dvx = alloc2float(nt, acqui->nrec); */
    /* 	memset(dobs->dvx[0],0,nt*acqui->nrec*sizeof(float)); */
    /* 	memset(dcal->dvx[0],0,nt*acqui->nrec*sizeof(float)); */
    /* 	memset(dres->dvx[0],0,nt*acqui->nrec*sizeof(float)); */
    /* } */
    /* read_data(dobs);//read observed data */
    /* setup_data_weight(); */

    /* image = alloc2float(ng1,ng2); */
    /* memset(image[0],0,ng12*sizeof(float)); */

    /* timestepping_init(wfwd); */
    /* timestepping_init(wadj); */
    /* setup_rho_cij(rho,vp,vs); */
    /* vpmax = examine_dt_dx(); */
    /* computing_box_init(vpmax, false); */
    /* computing_box_init(vpmax, true); */
    /* mass_matrix_init();//mass matrix built based on medium properties */
    /* mass_matrix_abc(rho,vp,vs); */
    /* mass_matrix_inverse(); */

    /* checkpoint_init(); */
    /* cp_binomial_redistribute(cpit,nt/dr,nc); //cp_binomial_redistribute(cpit,nt,nc); */
    /* steps = 0; ic = 0; */
    /* for(it = 0; it<nt; it++){ */
    /*     if(iproc == 0 && it%50 == 0) printf("it-----%d\n", it); */

    /* 	timestepping_prediction(wfwd->uz,wfwd->ux,wfwd->vz,wfwd->vx,it,false); */
    /* 	timestepping_resolution(wfwd->uz,wfwd->ux,wfwd->az,wfwd->ax,it,false); */
    /* 	add_source(wfwd->uz,wfwd->ux,it); */
    /* 	apply_abc(wfwd->az,wfwd->ax,wfwd->vz,wfwd->vx,rho,vp,vs); */
    /* 	timestepping_correction(wfwd->uz,wfwd->ux,wfwd->vz,wfwd->vx,wfwd->az,wfwd->ax,it,false); */

    /* 	if(it == cpit[ic]*dr) {//it is a checkpoint, store wavefield */
    /* 	    //printf("cp[%d] = %d\n",ic,it); */
    /* 	    checkpoint_transfer(false,wfwd,ic); //c2w = false */
    /* 	    ic++;//update counter ic */
    /* 	} */
    /* 	steps++; */
    /* } */

    /* rtm_adjoint_source(); */
    /* for(it = nt-2; it >= 0; it--){ */
    /*     if(iproc == 0 && it%50 == 0) printf("it-----%d\n", it); */

    /* 	//1. adjoint simulation */
    /* 	timestepping_prediction(wadj->uz,wadj->ux,wadj->vz,wadj->vx,it,true); */
    /* 	timestepping_resolution(wadj->uz,wadj->ux,wadj->az,wadj->ax,it,true); */
    /* 	add_adjoint_source(acqui,wadj->az,wadj->ax,it); */
    /* 	apply_abc(wadj->az,wadj->ax,wadj->vz,wadj->vx,rho,vp,vs); */
    /* 	timestepping_correction(wadj->uz,wadj->ux,wadj->vz,wadj->vx,wadj->az,wadj->ax,it,true); */

    /* 	if(it%dr == 0){ */
    /* 	    //2. reconstruct forward wavefield using binomial checkpointing */
    /* 	    //first, find the closest checkpoint prior to current time step it */
    /* 	    ic = nc-1; */
    /* 	    while(ic >= 0 && it<cpit[ic]*dr) ic--;//then it >= cpit[ic]*dr */
    /* 	    checkpoint_transfer(true,wfwd,ic);//c2w = true,wfwd now at cpit[ic]*dr */

    /* 	    if(it>cpit[ic]*dr){//step it is not checkpoint */
    /* 		//redistribute idle checkpoint between cpit[ic] and it */
    /* 		l = it/dr-cpit[ic]+1; */
    /* 		c = nc-ic; */
    /* 		if(l>2 && c>1){ */
    /* 		    shift = cpit[ic]; */
    /* 		    cp_binomial_redistribute(cpit+ic,l,c); */
    /* 		    for(i = 0; i<c; i++) cpit[i+ic] += shift; //printf("cp[%d] = %d\n",i+ic,cpit[i+ic]); */
    /* 		} */
    /* 		i = 1; */
    /* 		for(itt = cpit[ic]*dr+1; itt <= it; itt++){ */
    /* 		    //forward modeling */
    /* 		    timestepping_prediction(wfwd->uz,wfwd->ux,wfwd->vz,wfwd->vx,it,false); */
    /* 		    timestepping_resolution(wfwd->uz,wfwd->ux,wfwd->az,wfwd->ax,it,false); */
    /* 		    add_source(wfwd->uz,wfwd->ux,itt); */
    /* 		    apply_abc(wfwd->az,wfwd->ax,wfwd->vz,wfwd->vx,rho,vp,vs); */
    /* 		    timestepping_correction(wfwd->uz,wfwd->ux,wfwd->vz,wfwd->vx,wfwd->az,wfwd->ax,it,false); */

    /* 		    //store (nc-ic) snapshots into the idle checkpoints on the fly, may be used later */
    /* 		    while(ic+i<nc &&itt == cpit[ic+i]*dr){//store wavefield into checkpoint */
    /* 			checkpoint_transfer(false,wfwd,ic+i);//c2w = false */
    /* 			i++; */
    /* 		    } */
    /* 		    steps++; */
    /* 		} */

    /* 		//3. cross-correlation between forward field and adjoint field */
    /* 		// here, the image is the density gradient in FWI */
    /* 		for(i2 = 0; i2<ng2; i2++){ */
    /* 		    for(i1 = 0; i1<ng1; i1++){ */
    /* 			image[i2][i1] += wfwd->vx[i2][i1]*wadj->vx[i2][i1] +wfwd->vz[i2][i1]*wadj->vz[i2][i1]; */
    /* 		    }	 */
    /* 		} */

    /* 	    } */
    /* 	} */
    /* } */
    /* printf("steps to recompute incident field = %d\n",steps); */

    /* MPI_Allreduce(image[0],vp[0],ng12,MPI_FLOAT,MPI_SUM,MPI_COMM_WORLD); */
    /* memcpy(image[0],vp[0],ng12*sizeof(float)); */
    /* MPI_Barrier(MPI_COMM_WORLD); */
    /* if(iproc == 0){ */
    /* 	fp = fopen("image.bin","wb"); */
    /* 	fwrite(image[0],ng12*sizeof(float),1,fp); */
    /* 	fclose(fp); */
    /* } */

    /* free2float(image); */
    /* checkpoint_close(); */
    /* computing_box_close(false); */
    /* computing_box_close(true); */
    /* timestepping_close(wfwd); */
    /* timestepping_close(wadj); */
    /* free1(wfwd); */
    /* free1(wadj); */
    /* if(idat_vz == 1) { */
    /* 	free2float(dobs->dvz); */
    /* 	free2float(dcal->dvz); */
    /* 	free2float(dres->dvz); */
    /* } */
    /* if(idat_vx == 1) { */
    /* 	free2float(dobs->dvx); */
    /* 	free2float(dcal->dvx); */
    /* 	free2float(dres->dvx); */
    /* } */
    /* free1(dobs); */
    /* free1(dcal); */
    /* free1(dres); */
}
