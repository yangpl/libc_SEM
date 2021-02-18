/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"
#include "mpi_info.h"

void read_data(pbdir_t *pbdir)
/*< read observed data according to shot/process index >*/
{
  char fname1[sizeof("dat_vz0000")];
  char fname2[sizeof("dat_vx0000")];
  FILE *fp;
    
  if(pbdir->idat_vz == 1){
    sprintf(fname1, "dat_vz%04d", iproc);
    fp = fopen(fname1,"rb");
    if(fp == NULL) { fprintf(stderr,"error opening file\n"); exit(1);}
    fread(pbdir->dobs_vz[0], pbdir->nt*acqui->nrec*sizeof(float), 1, fp);
    fclose(fp);
  }
  if(pbdir->idat_vx == 1){
    sprintf(fname2, "dat_vx%04d", iproc);
    fp = fopen(fname2,"rb");
    if(fp == NULL) { fprintf(stderr,"error opening file\n"); exit(1);}
    fread(pbdir->dobs_vx[0], pbdir->nt*acqui->nrec*sizeof(float), 1, fp);
    fclose(fp);
  }
}

void write_data(pbdir_t * pbdir)
/*< write synthetic data for each shot/process >*/
{
  char fname1[sizeof("dat_vz0000")];
  char fname2[sizeof("dat_vx0000")];
  FILE *fp;

  if(pbdir->idat_vz == 1){
    sprintf(fname1, "dat_vz%04d", iproc);
    fp = fopen(fname1,"wb");
    if(fp == NULL) { fprintf(stderr,"error opening file\n"); exit(1);}
    fwrite(pbdir->dcal_vz[0], pbdir->nt*acqui->nrec*sizeof(float), 1, fp);
    fclose(fp);
  }
  if(pbdir->idat_vx == 1){
    sprintf(fname2, "dat_vx%04d", iproc);
    fp = fopen(fname2,"wb");
    if(fp == NULL) { fprintf(stderr,"error opening file\n"); exit(1);}
    fwrite(pbdir->dcal_vx[0], pbdir->nt*acqui->nrec*sizeof(float), 1, fp);
    fclose(fp);
  }

}
