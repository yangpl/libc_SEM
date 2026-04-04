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


//==================================================================
void mesh_init(acq_t *acq, sim_t *sim);
void mesh_valence_init(sim_t *sim);
void mesh_proj(acq_t *acq, sim_t *sim, int fd2sem, float **field_fd, float **field_sem);
void save_wavefield(sim_t *sim, char *filename, float **uz, float **ux);

void extract_wavefield(acq_t *acq, sim_t *sim, int it);

//==================================================================
void mass_matrix_init(sim_t *sim);
void mass_matrix_inverse();
void mass_matrix_abc(sim_t *sim);
void apply_abc(sim_t *sim, int adj);


//==================================================================
void examine_dt_dx(acq_t *acq, sim_t *sim);

//==================================================================
void timestepping_init(sim_t *sim, int adj);
void timestepping_close(sim_t *sim, int adj);
void timestepping_prediction(sim_t *sim, int it, int adj);
void timestepping_resolution(sim_t *sim, int it, int adj);
void timestepping_correction(sim_t *sim, int it, int adj);
void add_source(acq_t *acq, sim_t *sim, int it);

//==================================================================
void computing_box_init(acq_t *acq, sim_t *sim, int adj);
void computing_box_close(sim_t *sim, int adj);

void setup_rho_cij(sim_t *sim);

void write_data(acq_t *acq, sim_t *sim);

void do_modeling(sim_t *sim, acq_t *acq)
/*< perform forward modeling using SEM >*/
{
  int it, adj, itcheck;
  double time_now, time_forward, time_extract;
  FILE *fp;

  if(!getparint("itcheck", &itcheck)) itcheck = 500;

  if(sim->idat_vz == 1) {
    sim->dcal_vz = alloc2float(sim->nt, acq->nrec);
    memset(sim->dcal_vz[0], 0, sim->nt*acq->nrec*sizeof(float));
  }
  if(sim->idat_vx == 1) {
    sim->dcal_vx = alloc2float(sim->nt, acq->nrec);
    memset(sim->dcal_vx[0], 0, sim->nt*acq->nrec*sizeof(float));
  }
  adj = 0;
  timestepping_init(sim, adj);
  setup_rho_cij(sim);
  examine_dt_dx(acq, sim);
  computing_box_init(acq, sim, adj);
  mass_matrix_init(sim);
  mass_matrix_abc(sim);
  mass_matrix_inverse(sim);

  time_forward = time_extract = 0.;
  for(it = 0; it<sim->nt; it++){
    if(iproc == 0 && it%50 == 0) printf("it-----%d\n", it);

    time_now = MPI_Wtime();
    timestepping_prediction(sim, it, adj);
    timestepping_resolution(sim, it, adj);
    add_source(acq, sim, it);
    apply_abc(sim, adj);
    timestepping_correction(sim, it, adj);
    time_forward += MPI_Wtime()-time_now; 
    time_now = MPI_Wtime();

    extract_wavefield(acq, sim, it);
    time_extract += MPI_Wtime()-time_now;
    time_now = MPI_Wtime();
	
    if(iproc == 0 && it == itcheck){
      mesh_proj(acq, sim, 0, sim->fdrho, sim->fwd_uz);
      fp = fopen("uz.bin","wb");
      fwrite(sim->fdrho[0], sim->n12*sizeof(float),1,fp);
      fclose(fp);
      mesh_proj(acq, sim, 0, sim->fdrho, sim->fwd_ux);
      fp = fopen("ux.bin","wb");
      fwrite(sim->fdrho[0], sim->n12*sizeof(float),1,fp);
      fclose(fp);
      fflush(stdout);
      //save_wavefield("uzux.txt",wfwd->uz,wfwd->ux,coord,xi,ng1,ng2,ne1,ne2,N);
    }
  }
  write_data(acq, sim);

  if(iproc == 0){
    printf("------------------------------------------------\n");
    printf("time for forward modeling: %e s\n",time_forward);
    printf("time for extracting wavefield: %e s\n",time_extract);
    printf("------------------------------------------------\n");
  }


  computing_box_close(sim, adj);
  timestepping_close(sim, adj);
  if(sim->idat_vz == 1) free2float(sim->dcal_vz);
  if(sim->idat_vx == 1) free2float(sim->dcal_vx);

}

