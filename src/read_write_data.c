/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"
#include "mpi_info.h"

void read_data(acq_t *acq, sim_t *sim)
/*< read observed data according to shot/process index >*/
{
  char fname1[sizeof("dat_vz0000")];
  char fname2[sizeof("dat_vx0000")];
  FILE *fp;
    
  if(sim->idat_vz == 1){
    sprintf(fname1, "dat_vz%04d", iproc);
    fp = fopen(fname1,"rb");
    if(fp == NULL) { fprintf(stderr,"error opening file\n"); exit(1);}
    fread(sim->dobs_vz[0], sim->nt*acq->nrec*sizeof(float), 1, fp);
    fclose(fp);
  }
  if(sim->idat_vx == 1){
    sprintf(fname2, "dat_vx%04d", iproc);
    fp = fopen(fname2,"rb");
    if(fp == NULL) { fprintf(stderr,"error opening file\n"); exit(1);}
    fread(sim->dobs_vx[0], sim->nt*acq->nrec*sizeof(float), 1, fp);
    fclose(fp);
  }
}

void write_data(acq_t *acq, sim_t * sim)
/*< write synthetic data for each shot/process >*/
{
  char fname1[sizeof("dat_vz0000")];
  char fname2[sizeof("dat_vx0000")];
  FILE *fp;

  if(sim->idat_vz == 1){
    sprintf(fname1, "dat_vz%04d", iproc);
    fp = fopen(fname1,"wb");
    if(fp == NULL) { fprintf(stderr,"error opening file\n"); exit(1);}
    fwrite(sim->dcal_vz[0], sim->nt*acq->nrec*sizeof(float), 1, fp);
    fclose(fp);
  }
  if(sim->idat_vx == 1){
    sprintf(fname2, "dat_vx%04d", iproc);
    fp = fopen(fname2,"wb");
    if(fp == NULL) { fprintf(stderr,"error opening file\n"); exit(1);}
    fwrite(sim->dcal_vx[0], sim->nt*acq->nrec*sizeof(float), 1, fp);
    fclose(fp);
  }

}
