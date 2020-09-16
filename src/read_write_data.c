/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"

void read_data(data_type *dobs)
/*< read observed data according to shot/process index >*/
{
  char fname1[sizeof("dat_vz0000")];
  char fname2[sizeof("dat_vx0000")];
    FILE *fp;

    
    if(idat_vz==1){
	sprintf(fname1, "dat_vz%04d", iproc);
	fp=fopen(fname1,"rb");
	if(fp==NULL) { fprintf(stderr,"error opening file\n"); exit(1);}
	fread(dobs->dvz[0], nt*acqui->nrec*sizeof(float), 1, fp);
	fclose(fp);
    }
    if(idat_vx==1){
	sprintf(fname2, "dat_vx%04d", iproc);
	fp=fopen(fname2,"rb");
	if(fp==NULL) { fprintf(stderr,"error opening file\n"); exit(1);}
	fread(dobs->dvx[0], nt*acqui->nrec*sizeof(float), 1, fp);
	fclose(fp);
    }
}

void write_data(data_type *dcal)
/*< write synthetic data for each shot/process >*/
{
  char fname1[sizeof("dat_vz0000")];
  char fname2[sizeof("dat_vx0000")];
    FILE *fp;

    if(idat_vz==1){
	sprintf(fname1, "dat_vz%04d", iproc);
	fp=fopen(fname1,"wb");
	if(fp==NULL) { fprintf(stderr,"error opening file\n"); exit(1);}
	fwrite(dcal->dvz[0], nt*acqui->nrec*sizeof(float), 1, fp);
	fclose(fp);
    }
    if(idat_vx==1){
	sprintf(fname2, "dat_vx%04d", iproc);
	fp=fopen(fname2,"wb");
	if(fp==NULL) { fprintf(stderr,"error opening file\n"); exit(1);}
	fwrite(dcal->dvx[0], nt*acqui->nrec*sizeof(float), 1, fp);
	fclose(fp);
    }
}
