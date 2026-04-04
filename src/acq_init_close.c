/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"
#include "mpi_info.h"

void acq_init(acq_t *acq, sim_t *sim)
/*< read acquisition file to initialize acquisition geometry >*/
{
  char *acqfile;
  static int nd = 10000;//maximum dimensions/receivers per shot
  float rd1[nd],rd2[nd],rd3[nd];
  float zs,xs,ys,zr,xr,yr,xx,yy;
  int isreceiver,isrc,irec,nrec,iseof,ie1,ie2;
  float dze,dxe,z0,x0,y0,zmin,zmax,wx,wz,xi,eta,tmp;
  FILE *fp;

  if(!getparfloat("zmin", &acq->zmin)) acq->zmin = 0;
  if(!getparfloat("zmax", &acq->zmax)) acq->zmax = acq->zmin+(sim->n1-1)*sim->d1;
  if(!getparfloat("xmin", &acq->xmin)) acq->xmin = 0;
  if(!getparfloat("xmax", &acq->xmax)) acq->xmax = acq->xmin+(sim->n2-1)*sim->d2;
  if(!getparstring("acquifile", &acqfile)) err("must give acquifile =  ");
  if(sim->mode != 0) { //check input data is in SU or binary format
    if(!getparint("idat_su", &sim->idat_su)) sim->idat_su = 0;
  }

  acq->nsrc = 1;//by default, each process handles one shot
  fp = fopen(acqfile,"r");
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
  acq->nrec = nrec;//fill it by counting
  printf("iproc = %d nrec = %d, (zs,xs) = (%.2f,%.2f)\n",iproc,nrec,zs,xs);

  //allocate memory for source and receivers
  acq->s1 = alloc1float(acq->nsrc);
  acq->s2 = alloc1float(acq->nsrc);
  acq->s3 = alloc1float(acq->nsrc);
  sim->ies1 = alloc1int(acq->nsrc);
  sim->ies2 = alloc1int(acq->nsrc);
  sim->xis1 = alloc1float(acq->nsrc);
  sim->xis2 = alloc1float(acq->nsrc);
  acq->r1 = alloc1float(acq->nrec);
  acq->r2 = alloc1float(acq->nrec);
  acq->r3 = alloc1float(acq->nrec);
  sim->ier1 = alloc1int(acq->nrec);
  sim->ier2 = alloc1int(acq->nrec);
  sim->xir1 = alloc1float(acq->nrec);
  sim->xir2 = alloc1float(acq->nrec);

  dxe = (acq->xmax-acq->xmin)/sim->ne2;
  zmax = acq->zmax;
  for(irec = 0; irec<acq->nrec; irec++){
    //coordinate of receivers, origin stripped out
    z0 = rd1[irec];//-acq->zmin;
    x0 = rd2[irec];//-acq->xmin;
    y0 = rd3[irec];

    tmp = x0/dxe;
    ie2 = (int)tmp;
    wx = tmp-ie2;
    eta = 2.*wx-1.;

    //topo at current point
    zmin = (1.-wx)*sim->topo[ie2] + wx*sim->topo[ie2+1];
    dze = (zmax-zmin)/sim->ne1;

    tmp = (z0-zmin)/dze;
    ie1 = (int)tmp;
    wz = tmp-ie1;
    xi = 2.*wz-1.;

    acq->r1[irec] = z0;
    acq->r2[irec] = x0;
    acq->r3[irec] = y0;
    sim->ier1[irec] = ie1;
    sim->ier2[irec] = ie2;
    sim->xir1[irec] = xi;
    sim->xir2[irec] = eta;
  }
  for(isrc = 0; isrc<acq->nsrc; isrc++){
    //coordinate of sources, origin stripped out
    z0 = zs;//-acq->zmin;
    x0 = xs;//-acq->xmin;
    y0 = ys;

    tmp = x0/dxe;
    ie2 = (int)tmp;
    wx = tmp-ie2;
    eta = 2.*wx-1.;

    //topo at current point
    zmin = (1.-wx)*sim->topo[ie2] + wx*sim->topo[ie2+1];
    dze = (zmax-zmin)/sim->ne1;

    tmp = (z0-zmin)/dze;
    ie1 = (int)tmp;
    wz = tmp-ie1;
    xi = 2.*wz-1.;

    acq->s1[isrc] = z0;
    acq->s2[isrc] = x0;
    acq->s3[isrc] = y0;
    sim->ies1[isrc] = ie1;
    sim->ies2[isrc] = ie2;
    sim->xis1[isrc] = xi;
    sim->xis2[isrc] = eta;
  }

  //find the mimumum element size to check CFL condition
  acq->dxe = (acq->xmax-acq->xmin)/sim->ne2;
  acq->dze = (acq->zmax-acq->zmin)/sim->ne1;    
  for(ie2 = 0; ie2 <= sim->ne2; ie2++){
    dze = (acq->zmax-sim->topo[ie2])/sim->ne1;
    if(acq->dze>dze) acq->dze = dze;
  }
}

void acq_close(acq_t *acq, sim_t *sim)
/*< free the allocated variables for acquisition >*/
{
  free1float(acq->s1);
  free1float(acq->s2);
  free1float(acq->s3);
  free1int(sim->ies1);
  free1int(sim->ies2);
  free1float(sim->xis1);
  free1float(sim->xis2);

  free1float(acq->r1);
  free1float(acq->r2);
  free1float(acq->r3);
  free1int(sim->ier1);
  free1int(sim->ier2);
  free1float(sim->xir1);
  free1float(sim->xir2);
}

