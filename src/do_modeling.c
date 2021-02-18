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
#include "mpi_info.h"

void do_modeling(pbdir_t *pbdir, acqui_t *acqui)
/*< perform forward modeling using SEM >*/
{
  int it, adj;
  double time_now, time_forward, time_extract;
  FILE *fp;

  adj = 0;    
  if(pbdir->idat_vz == 1) {
    pbdir->dcal_vz = alloc2float(pbdir->nt, acqui->nrec);
    memset(pbdir->dcal_vz[0], 0, pbdir->nt*acqui->nrec*sizeof(float));
  }
  if(pbdir->idat_vx == 1) {
    pbdir->dcal_vx = alloc2float(pbdir->nt, acqui->nrec);
    memset(pbdir->dcal_vx[0], 0, pbdir->nt*acqui->nrec*sizeof(float));
  }
  timestepping_init(pbdir, adj);
  setup_rho_cij(pbdir);
  examine_dt_dx(pbdir);
  computing_box_init(acqui, pbdir, adj);
  mass_matrix_init(pbdir);
  mass_matrix_abc(pbdir);
  mass_matrix_inverse(pbdir);

  time_forward = time_extract = 0.;
  for(it = 0; it<pbdir->nt; it++){
    if(iproc == 0 && it%50 == 0) printf("it-----%d\n", it);

    time_now = MPI_Wtime();
    timestepping_prediction(pbdir, it, adj);
    timestepping_resolution(pbdir, it, adj);
    add_source(pbdir, it, adj);
    apply_abc(pbdir, adj);
    timestepping_correction(pbdir, it, adj);
    time_forward += MPI_Wtime()-time_now; 
    time_now = MPI_Wtime();

    extract_wavefield(pbdir, it);
    time_extract += MPI_Wtime()-time_now;
    time_now = MPI_Wtime();
	
    if(iproc == 0 && it == 500){
      mesh_proj(pbdir, 0, pbdir->fdrho, pbdir->fwd_uz);
      fp = fopen("uz.bin","wb");
      fwrite(pbdir->fdrho[0], pbdir->n12*sizeof(float),1,fp);
      fclose(fp);
      mesh_proj(pbdir, 0, pbdir->fdrho, pbdir->fwd_ux);
      fp = fopen("ux.bin","wb");
      fwrite(pbdir->fdrho[0], pbdir->n12*sizeof(float),1,fp);
      fclose(fp);
      fflush(stdout);
      //save_wavefield("uzux.txt",wfwd->uz,wfwd->ux,coord,xi,ng1,ng2,ne1,ne2,N);
    }
  }
  write_data(pbdir);

  if(iproc == 0){
    printf("------------------------------------------------\n");
    printf("time for forward modeling: %e s\n",time_forward);
    printf("time for extracting wavefield: %e s\n",time_extract);
    printf("------------------------------------------------\n");
  }


  computing_box_close(acqui, adj);
  timestepping_close(pbdir, adj);
  if(pbdir->idat_vz == 1) free2float(pbdir->dcal_vz);
  if(pbdir->idat_vx == 1) free2float(pbdir->dcal_vx);

}

