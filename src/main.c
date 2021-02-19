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

int main(int argc, char **argv)
{
    MPI_Init(&argc,&argv);
    ierr = MPI_Comm_rank(MPI_COMM_WORLD, &iproc);
    ierr = MPI_Comm_size(MPI_COMM_WORLD, &nproc);

    initargs(argc, argv);//initialize arguments
    pbdir = (pbdir_t *) malloc(sizeof(pbdir_t));
    acqui = (acqui_t *) malloc(sizeof(acqui_t));

    if(!getparint("mode", &pbdir->mode)) pbdir->mode = 0;
    if(iproc == 0){
	printf("=====================================================\n");
	printf("      Welcome to 2D SEM for modeling and inversion   \n");
	printf("          Copyright (c) Pengliang Yang               \n");
	printf("           2018, Univ. Grenoble Alpes                \n");
	printf("=====================================================\n");
	if(pbdir->mode == 0) printf(" Forward modeling \n");
	else if(pbdir->mode == 1) printf(" FWI for medium parameters \n");
	else if(pbdir->mode == 2) printf(" RTM in the time domain \n");
	else if(pbdir->mode == 3) printf(" FWI source inversion \n");
	else if(pbdir->mode == 4) printf(" Output FWI gradient \n");
	printf("=====================================================\n");
    }
    pbdir_init(pbdir);
    acqui_init(pbdir, acqui);
    mesh_init(pbdir, acqui);
    ierr = MPI_Barrier(MPI_COMM_WORLD);
  
    //if(idat_su == 1) su_data_init(acquifile, acqui);
    //else acqui_init(acquifile, acqui);

    mesh_proj(pbdir, 1, pbdir->fdrho,pbdir->rho);
    mesh_proj(pbdir, 1, pbdir->fdvp,pbdir->vp);
    mesh_proj(pbdir, 1, pbdir->fdvs,pbdir->vs);
    
    //====================dothejobhere========================
    if(pbdir->mode == 0) do_modeling(pbdir, acqui); //mode = 0
    else if(pbdir->mode == 2) do_rtm(pbdir, acqui); //mode = 2
    else do_fwi(pbdir, acqui);//mode = 1,3,4

    ierr = MPI_Barrier(MPI_COMM_WORLD);
    pbdir_close(pbdir);
    acqui_close(acqui);
    free(pbdir);
    free(acqui);
    
    MPI_Finalize();
    return 0;
}
