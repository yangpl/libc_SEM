/* main program for wave modeling, migration and inversion using SEM */
/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include <mpi.h>
#include "cstd.h"
#include "sem2d.h"
#include "mpi_info.h"

int iproc, nproc, ierr;

void do_modeling(sim_t *sim, acq_t *acq);
void do_rtm(sim_t *sim, acq_t *acq);
void do_fwi(sim_t *sim, acq_t *acq);
void do_lsrtm(sim_t *sim, acq_t *acq);

void sim_init(acq_t *acq, sim_t *sim);
void sim_close(sim_t *sim);


void acq_init(acq_t *acq, sim_t *sim);
void acq_close(acq_t *acq, sim_t *sim);


void mesh_init(acq_t *acq, sim_t *sim);
void mesh_proj(acq_t *acq, sim_t *sim, int fd2sem, float **field_fd, float **field_sem);

int main(int argc, char **argv)
{
  sim_t *sim;
  acq_t *acq;
  
    MPI_Init(&argc,&argv);
    ierr = MPI_Comm_rank(MPI_COMM_WORLD, &iproc);
    ierr = MPI_Comm_size(MPI_COMM_WORLD, &nproc);

    initargs(argc, argv);//initialize arguments
    sim = (sim_t *) calloc(1, sizeof(sim_t));
    acq = (acq_t *) calloc(1, sizeof(acq_t));

    if(!getparint("mode", &sim->mode)) sim->mode = 0;
    if(iproc == 0){
	printf("=====================================================\n");
	printf("      SEM with full-misfit Tapenade adjoint   \n");
	printf("          Copyright (c) Pengliang Yang               \n");
	printf("        2023, Harbin Institute of Technology, China  \n");
	printf("=====================================================\n");
	if(sim->mode == 0) printf(" Forward modeling \n");
	else if(sim->mode == 1) printf(" FWI for medium parameters \n");
	else if(sim->mode == 2) printf(" RTM in the time domain \n");
	else if(sim->mode == 3) printf(" FWI source inversion \n");
	else if(sim->mode == 4) printf(" Output FWI gradient \n");
	printf("=====================================================\n");
    }
    if(sim->mode != 0 && sim->mode != 1 && sim->mode != 4)
      err("src_tapenade supports mode=0 (forward), 1 (FWI), 4 (gradient)");
    sim_init(acq, sim);
    acq_init(acq, sim);
    mesh_init(acq, sim);
    ierr = MPI_Barrier(MPI_COMM_WORLD);
  
    mesh_proj(acq, sim, 1, sim->fdrho, sim->rho);
    mesh_proj(acq, sim, 1, sim->fdvp, sim->vp);
    mesh_proj(acq, sim, 1, sim->fdvs, sim->vs);
    
    //====================do the job here========================
    if(sim->mode == 0) do_modeling(sim, acq); //mode = 0
    else do_fwi(sim, acq);//mode = 1,4

    ierr = MPI_Barrier(MPI_COMM_WORLD);
    sim_close(sim);
    acq_close(acq, sim);
    free(sim);
    free(acq);
    
    MPI_Finalize();
    return 0;
}
