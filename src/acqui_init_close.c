/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"
#include "segy.h"
#include "mpi_info.h"

void acqui_init(pbdir_t *pbdir, acqui_t *acqui)
/*< read acquisition file to initialize acquisition geometry >*/
{
  char *acquifile;
  static int nd = 10000;//maximum dimensions/receivers per shot
  float rd1[nd],rd2[nd],rd3[nd];
  float zs,xs,ys,zr,xr,yr,xx,yy;
  int isreceiver,isrc,irec,nrec,iseof,ie1,ie2;
  float dze,dxe,z0,x0,y0,zmin,zmax,wx,wz,xi,eta,tmp;
  FILE *fp;

  if(!getparfloat("zmin", &acqui->zmin)) acqui->zmin = 0;
  if(!getparfloat("zmax", &acqui->zmax)) acqui->zmax = acqui->zmin+(pbdir->n1-1)*pbdir->d1;
  if(!getparfloat("xmin", &acqui->xmin)) acqui->xmin = 0;
  if(!getparfloat("xmax", &acqui->xmax)) acqui->xmax = acqui->xmin+(pbdir->n2-1)*pbdir->d2;
  if(!getparstring("acquifile", &acquifile)) err("must give acquifile =  ");
  if(pbdir->mode != 0) { //check input data is in SU or binary format
    if(!getparint("idat_su", &pbdir->idat_su)) pbdir->idat_su = 0;
  }

  acqui->nsrc = 1;//by default, each process handles one shot
  fp = fopen(acquifile,"r");
  if(fp == NULL) err("file does not exist!"); 
  isrc = -1; nrec = 0;
  while(1){
    iseof = fscanf(fp,"%f %f %f %f %f %d",&zr,&xr,&yr,&xx,&yy,&isreceiver);
    if(iseof == EOF)
      break;
    else{
      if(isreceiver == 1){//a receiver line
	rd1[nrec] = zr;
	rd2[nrec] = xr;
	rd3[nrec] = yr;
	nrec++;
      }else{// a source line, origin of axes stripped out
	isrc++;
	if(isrc>iproc) break;
	zs = zr;
	xs = xr;
	ys = yr;
	nrec = 0;//start to count number of receivers from 0
      }
    }
  }
  fclose(fp);
  acqui->nrec = nrec;//fill it by counting
  printf("iproc = %d nrec = %d, (zs,xs) = (%.2f,%.2f)\n",iproc,nrec,zs,xs);

  //allocate memory for source and receivers
  acqui->s1 = alloc1float(acqui->nsrc);
  acqui->s2 = alloc1float(acqui->nsrc);
  acqui->s3 = alloc1float(acqui->nsrc);
  acqui->ies1 = alloc1int(acqui->nsrc);
  acqui->ies2 = alloc1int(acqui->nsrc);
  acqui->xis1 = alloc1float(acqui->nsrc);
  acqui->xis2 = alloc1float(acqui->nsrc);
  acqui->r1 = alloc1float(acqui->nrec);
  acqui->r2 = alloc1float(acqui->nrec);
  acqui->r3 = alloc1float(acqui->nrec);
  acqui->ier1 = alloc1int(acqui->nrec);
  acqui->ier2 = alloc1int(acqui->nrec);
  acqui->xir1 = alloc1float(acqui->nrec);
  acqui->xir2 = alloc1float(acqui->nrec);

  dxe = (acqui->xmax-acqui->xmin)/pbdir->ne2;
  zmax = acqui->zmax;
  for(irec = 0; irec<acqui->nrec; irec++){
    //coordinate of receivers, origin stripped out
    z0 = rd1[irec];//-acqui->zmin;
    x0 = rd2[irec];//-acqui->xmin;
    y0 = rd3[irec];

    tmp = x0/dxe;
    ie2 = (int)tmp;
    wx = tmp-ie2;
    eta = 2.*wx-1.;

    //topo at current point
    zmin = (1.-wx)*pbdir->topo[ie2] + wx*pbdir->topo[ie2+1];
    dze = (zmax-zmin)/pbdir->ne1;

    tmp = (z0-zmin)/dze;
    ie1 = (int)tmp;
    wz = tmp-ie1;
    xi = 2.*wz-1.;

    acqui->r1[irec] = z0;
    acqui->r2[irec] = x0;
    acqui->r3[irec] = y0;
    acqui->ier1[irec] = ie1;
    acqui->ier2[irec] = ie2;
    acqui->xir1[irec] = xi;
    acqui->xir2[irec] = eta;
  }
  for(isrc = 0; isrc<acqui->nsrc; isrc++){
    //coordinate of sources, origin stripped out
    z0 = zs;//-acqui->zmin;
    x0 = xs;//-acqui->xmin;
    y0 = ys;

    tmp = x0/dxe;
    ie2 = (int)tmp;
    wx = tmp-ie2;
    eta = 2.*wx-1.;

    //topo at current point
    zmin = (1.-wx)*pbdir->topo[ie2] + wx*pbdir->topo[ie2+1];
    dze = (zmax-zmin)/pbdir->ne1;

    tmp = (z0-zmin)/dze;
    ie1 = (int)tmp;
    wz = tmp-ie1;
    xi = 2.*wz-1.;

    acqui->s1[isrc] = z0;
    acqui->s2[isrc] = x0;
    acqui->s3[isrc] = y0;
    acqui->ies1[isrc] = ie1;
    acqui->ies2[isrc] = ie2;
    acqui->xis1[isrc] = xi;
    acqui->xis2[isrc] = eta;
  }

  //find the mimumum element size to check CFL condition
  acqui->dxe = (acqui->xmax-acqui->xmin)/pbdir->ne2;
  acqui->dze = (acqui->zmax-acqui->zmin)/pbdir->ne1;    
  for(ie2 = 0; ie2 <= pbdir->ne2; ie2++){
    dze = (acqui->zmax-pbdir->topo[ie2])/pbdir->ne1;
    if(acqui->dze>dze) acqui->dze = dze;
  }
}

void acqui_close(acqui_t *acqui)
/*< free the allocated variables for acquisition >*/
{
  free1float(acqui->s1);
  free1float(acqui->s2);
  free1float(acqui->s3);
  free1int(acqui->ies1);
  free1int(acqui->ies2);
  free1float(acqui->xis1);
  free1float(acqui->xis2);

  free1float(acqui->r1);
  free1float(acqui->r2);
  free1float(acqui->r3);
  free1int(acqui->ier1);
  free1int(acqui->ier2);
  free1float(acqui->xir1);
  free1float(acqui->xir2);
}


/* void su_data_init(char *filename, acqui_t *acqui) */
/* /\*< read SU file to initialize acquisition geometry >*\/ */
/* { */
/*   unsigned short ns; */
/*   unsigned long int filesize; */
/*   trace_header *trhdr; */
/*   float zs,xs,zr,xr, **trace; */
/*   int isrc,irec,ie1,ie2; */
/*   float dze,dxe,z0,x0,zmin,zmax,wx,wz,xi,eta,tmp; */
/*   FILE *fp; */

/*   acqui->nsrc = 1;//by default 1 shot per process */
/*   fp = fopen(filename,"rb"); */
/*   if(fp == NULL) err("File does not exist!"); */
/*   fseek(fp, 114, SEEK_SET );//pointer skips first 114 bytes */
/*   fread(&ns, 2, 1,fp); // ns 115-116 byte in the trace header */

/*   fseek(fp, 0, SEEK_END);//pointer goes to the end of the file */
/*   filesize = ftell(fp);//ftell tells you the number of bytes the file has */
/*   //each trace starts with 240 bytes header, */
/*   //then proceeds with ns samples in float point. */
/*   acqui->nrec = filesize/(240+ns*4); */

/*   rewind(fp);//pointer goes to the beginning of the file */
/*   trhdr = alloc1(acqui->nrec,sizeof(trace_header)); */
/*   trace = alloc2float(ns,acqui->nrec); */
/*   for(irec = 0; irec<acqui->nrec; irec++){ */
/*     fread(trhdr,240,1,fp); */
/*     fread(trace[irec],ns*sizeof(float),1,fp); */
/*   } */
/*   fclose(fp); */
/*   fflush(stdout); */
/*   //neeed to check whether nt == ns: if not, interpolate the traces */

/*   //allocate memory for source and receivers */
/*   acqui->s1 = alloc1float(acqui->nsrc); */
/*   acqui->s2 = alloc1float(acqui->nsrc); */
/*   //acqui->s3 = alloc1float(acqui->nsrc); */
/*   acqui->ies1 = alloc1int(acqui->nsrc); */
/*   acqui->ies2 = alloc1int(acqui->nsrc); */
/*   //acqui->ies3 = alloc1int(acqui->nsrc); */
/*   acqui->xis1 = alloc1float(acqui->nsrc); */
/*   acqui->xis2 = alloc1float(acqui->nsrc); */
/*   //acqui->xis3 = alloc1float(acqui->nsrc); */
/*   acqui->r1 = alloc1float(acqui->nrec); */
/*   acqui->r2 = alloc1float(acqui->nrec); */
/*   //acqui->r3 = alloc1float(acqui->nrec); */
/*   acqui->ier1 = alloc1int(acqui->nrec); */
/*   acqui->ier2 = alloc1int(acqui->nrec); */
/*   //acqui->ier3 = alloc1int(acqui->nrec); */
/*   acqui->xir1 = alloc1float(acqui->nrec); */
/*   acqui->xir2 = alloc1float(acqui->nrec); */
/*   //acqui->xir3 = alloc1float(acqui->nrec); */

/*   dxe = (acqui->xmax-acqui->xmin)/ne2; */
/*   zmax = acqui->zmax; */
/*   //receiver position from SU header */
/*   for(irec = 0; irec< acqui->nrec; irec++){ */
/*     if(trhdr[irec].scalel == 0) tmp = 1.; */
/*     else if(trhdr[irec].scalel>0) tmp = trhdr[irec].scalel; */
/*     else tmp = 1./fabs(trhdr[irec].scalel); */
/*     zr = (trhdr[irec].selev + trhdr[irec].sdepth)*tmp; */

/*     if(trhdr[irec].scalco == 0) tmp = 1.; */
/*     else if(trhdr[irec].scalco>0) tmp = trhdr[irec].scalco; */
/*     else tmp = 1./fabs(trhdr[irec].scalco); */
/*     xr = trhdr[irec].sx * tmp; */
/*     //y0 = trhdr[irec].sx * tmp; */

/*     //coordinate of receivers, origin stripped out */
/*     z0 = zr-acqui->zmin; */
/*     x0 = xr-acqui->xmin; */

/*     tmp = x0/dxe; */
/*     ie2 = (int)tmp; */
/*     wx = tmp-ie2; */
/*     eta = 2.*wx-1.; */

/*     //topo at current point */
/*     zmin = (1.-wx)*pbdir->topo[ie2] + wx*pbdir->topo[ie2+1]; */
/*     dze = (zmax-zmin)/ne1; */

/*     tmp = (z0-zmin)/dze; */
/*     ie1 = (int)tmp; */
/*     wz = tmp-ie1; */
/*     xi = 2.*wz-1.; */

/*     acqui->r1[irec] = z0; */
/*     acqui->r2[irec] = x0; */
/*     acqui->ier1[irec] = ie1; */
/*     acqui->ier2[irec] = ie2; */
/*     acqui->xir1[irec] = xi; */
/*     acqui->xir2[irec] = eta; */
/*   } */
/*   for(isrc = 0; isrc< acqui->nsrc; isrc++){ */
/*     //source position from SU header */
/*     if(trhdr[isrc].scalel == 0) tmp = 1.; */
/*     else if(trhdr[isrc].scalel>0) tmp = trhdr[isrc].scalel; */
/*     else tmp = 1./fabs(trhdr[isrc].scalel); */
/*     zs = (trhdr[isrc].selev + trhdr[isrc].sdepth)*tmp; */

/*     if(trhdr[isrc].scalco == 0) tmp = 1.; */
/*     else if(trhdr[isrc].scalco>0) tmp = trhdr[isrc].scalco; */
/*     else tmp = 1./fabs(trhdr[isrc].scalco); */
/*     xs = trhdr[isrc].sx * tmp; */
/*     //ys = trhdr[isrc].sx * tmp; */

/*     //coordinate of sources, origin stripped out */
/*     z0 = zs-acqui->zmin; */
/*     x0 = xs-acqui->xmin; */

/*     tmp = x0/dxe; */
/*     ie2 = (int)tmp; */
/*     wx = tmp-ie2; */
/*     eta = 2.*wx-1.; */

/*     //topo at current point */
/*     zmin = (1.-wx)*pbdir->topo[ie2] + wx*pbdir->topo[ie2+1]; */
/*     dze = (zmax-zmin)/ne1; */

/*     tmp = (z0-zmin)/dze; */
/*     ie1 = (int)tmp; */
/*     wz = tmp-ie1; */
/*     xi = 2.*wz-1.; */

/*     acqui->s1[isrc] = z0; */
/*     acqui->s2[isrc] = x0; */
/*     acqui->ies1[isrc] = ie1; */
/*     acqui->ies2[isrc] = ie2; */
/*     acqui->xis1[isrc] = xi; */
/*     acqui->xis2[isrc] = eta; */
/*   } */

/*   //find the mimumum element size to check CFL condition */
/*   acqui->dxe = (acqui->xmax-acqui->xmin)/ne2; */
/*   acqui->dze = (acqui->zmax-acqui->zmin)/ne1;     */
/*   for(ie2 = 0; ie2 <= ne2; ie2++){ */
/*     dze = (acqui->zmax-pbdir->topo[ie2])/ne1; */
/*     if(acqui->dze>dze) acqui->dze = dze; */
/*   } */
/* } */
