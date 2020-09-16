/* elastic modeling using spectral element method (SEM) */
/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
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
#include "cstd.h"
#include "sem2d.h"

void do_modeling()
/*< perform forward modeling using SEM >*/
{
    int it;
    float vpmax;
    double time_now, time_forward, time_extract;
    FILE *fp;

    dcal=alloc1(1,sizeof(data_type));
    wfwd=alloc1(1,sizeof(wave_type));
    if(idat_vz==1) {
	dcal->dvz=alloc2float(nt, acqui->nrec);
	memset(dcal->dvz[0],0,nt*acqui->nrec*sizeof(float));
    }
    if(idat_vx==1) {
	dcal->dvx=alloc2float(nt, acqui->nrec);
	memset(dcal->dvx[0],0,nt*acqui->nrec*sizeof(float));
    }
    timestepping_init(wfwd);
    setup_rho_cij(rho,vp,vs);
    vpmax=examine_dt_dx();
    computing_box_init(vpmax, false);
    mass_matrix_init();//mass matrix built based on medium properties
    mass_matrix_abc(rho,vp,vs);
    mass_matrix_inverse();

    time_forward=time_extract=0.;
    for(it=0; it<nt; it++){
        if(iproc==0 && it%50==0) printf("it-----%d\n", it);

	time_now=MPI_Wtime();

	timestepping_prediction(wfwd->uz,wfwd->ux,wfwd->vz,wfwd->vx,it,false);
	timestepping_resolution(wfwd->uz,wfwd->ux,wfwd->az,wfwd->ax,it,false);
	add_source(wfwd->uz,wfwd->ux,it);
	apply_abc(wfwd->az,wfwd->ax,wfwd->vz,wfwd->vx,rho,vp,vs);
	timestepping_correction(wfwd->uz,wfwd->ux,wfwd->vz,wfwd->vx,wfwd->az,wfwd->ax,it,false);

	time_forward+=MPI_Wtime()-time_now; 
	time_now=MPI_Wtime();

	extract_wavefield(wfwd,dcal,it);
	time_extract+=MPI_Wtime()-time_now;
	time_now=MPI_Wtime();
	
        if(iproc==0 && it==500){
	    mesh_proj(false,fdrho,wfwd->uz,d1,d2,n1,n2);
	    fp=fopen("uz.bin","wb");
	    fwrite(fdrho[0],n12*sizeof(float),1,fp);
	    fclose(fp);
	    mesh_proj(false,fdrho,wfwd->ux,d1,d2,n1,n2);
	    fp=fopen("ux.bin","wb");
	    fwrite(fdrho[0],n12*sizeof(float),1,fp);
	    fclose(fp);
	    fflush(stdout);
	    //save_wavefield("uzux.txt",wfwd->uz,wfwd->ux,coord,xi,ng1,ng2,ne1,ne2,N);
        }
    }
    write_data(dcal);

    if(iproc==0){
	printf("------------------------------------------------\n");
	printf("time for forward modeling: %e s\n",time_forward);
	printf("time for extracting wavefield: %e s\n",time_extract);
	printf("------------------------------------------------\n");
    }

    computing_box_close(false);
    timestepping_close(wfwd);
    free1(wfwd);
    if(idat_vz==1) free2float(dcal->dvz);
    if(idat_vx==1) free2float(dcal->dvx);
    free1(dcal);
}

