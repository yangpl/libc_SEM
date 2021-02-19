#include "cstd.h"
#include "sem2d.h"
#include "mpi_info.h"


void pbdir_init(pbdir_t *pbdir)
{
  char *wltfile,*topofile,*vpfile,*vsfile,*rhofile;
  FILE *fp;
  
  if(!getparint("N", &pbdir->N)) pbdir->N = 4;//N-th order of lagrange polynomial, N+1 points
  if(!getparint("ne1", &pbdir->ne1)) pbdir->ne1 = 60; //number of elements in 1st dimension
  if(!getparint("ne2", &pbdir->ne2)) pbdir->ne2 = 64; //number of elements in 2nd dimension
  if(!getparfloat("dt",&pbdir->dt)) pbdir->dt = 0.001;//temporal sampling
  if(!getparint("nt", &pbdir->nt)) pbdir->nt = 600;   //total number of time steps
  if(!getparfloat("cflmax",&pbdir->cflmax)) pbdir->cflmax = 0.4; //maximum value for CFL condition
  if(!getparint("freesurf", &pbdir->freesurf)) pbdir->freesurf = 1;//free surface on for modeling, FWI
  if(!getparint("idat_vz", &pbdir->idat_vz)) pbdir->idat_vz = 1;//extract data vz
  if(!getparint("idat_vx", &pbdir->idat_vx)) pbdir->idat_vx = 1;//extract data vx
  if(!getparint("isrc_vz", &pbdir->isrc_vz)) pbdir->isrc_vz = 1;//inject point force vz 
  if(!getparint("isrc_vx", &pbdir->isrc_vx)) pbdir->isrc_vx = 0;//inject point force vx
  if(!getparfloat("mzz", &pbdir->mzz)) pbdir->mzz = 0;//moment tensor mzz
  if(!getparfloat("mxx", &pbdir->mxx)) pbdir->mxx = 0;//moment tensor mxx
  if(!getparfloat("mzx", &pbdir->mzx)) pbdir->mzx = 0;//moment tensor mzx
  if(!getparint("isrc_mzz", &pbdir->isrc_mzz)) pbdir->isrc_mzz = 0;//1 = inject, 0 = not inject mzz
  if(!getparint("isrc_mxx", &pbdir->isrc_mxx)) pbdir->isrc_mxx = 0;//1 = inject, 0 = not inject mxx
  if(!getparint("isrc_mzx", &pbdir->isrc_mzx)) pbdir->isrc_mzx = 0;//1 = inject, 0 = not inject mzx
  if(!getparint("n1", &pbdir->n1)) err("must give n1 =  for FD grid");
  if(!getparint("n2", &pbdir->n2)) err("must give n2 =  for FD grid");
  if(!getparfloat("d1", &pbdir->d1)) err("must give d1 =  for FD grid"); 
  if(!getparfloat("d2", &pbdir->d2)) err("must give d2 =  for FD grid");
  if(!getparfloat("freqmax", &pbdir->freqmax)) err("must give freqmax =  for wavelet");

  if(!getparstring("wltfile",&wltfile)) err("mute give wltfile =  ");
  if(!(getparstring("vpfile",&vpfile))) err("must give vpfile =  ");
  if(!(getparstring("vsfile",&vsfile))) err("must give vsfile =  ");
  if(!(getparstring("rhofile",&rhofile))) err("must give rhofile =  ");
  if(!(getparstring("topofile",&topofile))) err("must give topofile =  ");

  pbdir->ng1 = pbdir->ne1*pbdir->N+1; //global number of degree of freedom
  pbdir->ng2 = pbdir->ne2*pbdir->N+1; //global number of degree of freedom
  pbdir->ng12 = pbdir->ng1*pbdir->ng2;
  pbdir->n12 = pbdir->n1*pbdir->n2;
  if(iproc == 0){
    printf("N = %d\n", pbdir->N);
    printf("ne1 = %d\n", pbdir->ne1);
    printf("ne2 = %d\n", pbdir->ne2);
    printf("n1 = %d\n", pbdir->n1);
    printf("n2 = %d\n", pbdir->n2);
    printf("ng1 = %d\n", pbdir->ng1);
    printf("ng2 = %d\n", pbdir->ng2);
    printf("nt = %d\n", pbdir->nt);
    printf("dt = %g\n", pbdir->dt);
  }

  pbdir->fdvp = alloc2float(pbdir->n1, pbdir->n2);
  pbdir->fdvs = alloc2float(pbdir->n1, pbdir->n2);
  pbdir->fdrho = alloc2float(pbdir->n1, pbdir->n2);
  pbdir->xi = alloc1float(pbdir->N+1); //GLL points
  pbdir->wi = alloc1float(pbdir->N+1); //GLL weights
  pbdir->dlag = alloc2float(pbdir->N+1, pbdir->N+1); //derivatives of Lagrange polynomial
  pbdir->map1 = alloc2int(pbdir->N+1, pbdir->ne1);
  pbdir->map2 = alloc2int(pbdir->N+1, pbdir->ne2);
  pbdir->wlt = alloc1float(pbdir->nt); //source wavelet
  pbdir->rho = alloc2float(pbdir->ng1, pbdir->ng2);
  pbdir->vp = alloc2float(pbdir->ng1, pbdir->ng2);
  pbdir->vs = alloc2float(pbdir->ng1, pbdir->ng2);
  pbdir->c11 = alloc2float(pbdir->ng1, pbdir->ng2);
  pbdir->c13 = alloc2float(pbdir->ng1, pbdir->ng2);
  pbdir->c33 = alloc2float(pbdir->ng1, pbdir->ng2);
  pbdir->c55 = alloc2float(pbdir->ng1, pbdir->ng2);
  pbdir->Mz = alloc2float(pbdir->ng1, pbdir->ng2);
  pbdir->Mx = alloc2float(pbdir->ng1, pbdir->ng2);
  pbdir->Je = alloc4float(pbdir->N+1, pbdir->N+1, pbdir->ne1, pbdir->ne2);
  pbdir->xi_z = alloc4float(pbdir->N+1, pbdir->N+1, pbdir->ne1, pbdir->ne2);
  pbdir->xi_x = alloc4float(pbdir->N+1, pbdir->N+1, pbdir->ne1, pbdir->ne2);
  pbdir->eta_z = alloc4float(pbdir->N+1, pbdir->N+1, pbdir->ne1, pbdir->ne2);
  pbdir->eta_x = alloc4float(pbdir->N+1, pbdir->N+1, pbdir->ne1, pbdir->ne2);
  pbdir->coord = alloc4float(2, 4, pbdir->ne1, pbdir->ne2);
  pbdir->tmpz1 = alloc2float(pbdir->N+1, pbdir->N+1);
  pbdir->tmpx1 = alloc2float(pbdir->N+1, pbdir->N+1);
  pbdir->tmpz2 = alloc2float(pbdir->N+1, pbdir->N+1);
  pbdir->tmpx2 = alloc2float(pbdir->N+1, pbdir->N+1);
  pbdir->w1 = alloc1float(pbdir->N+1);
  pbdir->w2 = alloc1float(pbdir->N+1);
  pbdir->topo = alloc1float(pbdir->ne2+1);

  //GLL points, weights and the derivates of Lagrange polynomial
  gll_init(pbdir->N, pbdir->ne1, pbdir->ne2, pbdir->xi, pbdir->wi, pbdir->dlag, pbdir->map1, pbdir->map2);

  fp = fopen(wltfile,"rb");
  if(fp == NULL) err("cannot open wltfile = %s",wltfile);
  if(fread(pbdir->wlt,sizeof(float), pbdir->nt,fp) != pbdir->nt)
    err("error reading vsfile = %s",wltfile);
  fclose(fp);
  fp = fopen(vpfile,"rb");
  if(fp == NULL) err("cannot open vpfile = %s",vpfile);
  if(fread(pbdir->fdvp[0],sizeof(float),pbdir->n12,fp) != pbdir->n12)
    err("error reading vpfile = %s",vpfile);
  fclose(fp);
  fp = fopen(vsfile,"rb");
  if(fp == NULL) err("cannot open vsfile = %s",vsfile);
  if(fread(pbdir->fdvs[0],sizeof(float),pbdir->n12,fp) != pbdir->n12)
    err("error reading vsfile = %s",vsfile);
  fclose(fp);
  fp = fopen(rhofile,"rb");
  if(fp == NULL) err("cannot open rhofile = %s",rhofile);
  if(fread(pbdir->fdrho[0],sizeof(float),pbdir->n12,fp) != pbdir->n12)
    err("error reading rhofile = %s \n",rhofile);
  fclose(fp);

    /*
    fp = fopen(topofile,"r");
    if(fp == NULL){fprintf(stderr,"error opening file");exit(1);}
    int nline = 0;//count the number of lines in the file
    while(!feof(fp)) { if(fgetc(fp) ==  '\n') nline++; }
    rewind(fp);

    ztopo = alloc1float(nlines);
    xtopo = alloc1float(nlines);
    for(int i = 0; i<nlines; i++) fscanf(fp,"%f %f",&ztopo[i],&xtopo[i]);
    fclose(fp);

    //sort xtopo in ascending order, switch ztopo at the same time
    for(int i = 0; i < nlines; i++) {
    for (int j = i + 1; j < nlines; j++){
    if (xtopo[i] > xtopo[j]) {
    float a = xtopo[i];
    xtopo[i] = xtopo[j];
    xtopo[j] = a;
		
    a = ztopo[i];
    ztopo[i] = ztopo[j];
    ztopo[j] = a;
    }
    }
    }    
  */
  //2.5 x period in sinusoidal shape
  for(int ie2 = 0; ie2 <= pbdir->ne2; ie2++)	{
    //pbdir->topo[ie2] = 50*(1.+cos(2.*PI*4.*ie2/ne2));
    pbdir->topo[ie2] = 0.;
  }
  if(iproc == 0){ 
    fp = fopen(topofile,"w");
    for(int ie2 = 0; ie2 <= pbdir->ne2; ie2++) {
      float x0 = (acqui->xmax-acqui->xmin)*ie2/pbdir->ne2;
      float z0 = pbdir->topo[ie2];
      fprintf(fp,"%f \t %f\n", z0, x0);
    }
    fclose(fp);
  }
    

}


void pbdir_close(pbdir_t *pbdir)
{
  free2float(pbdir->fdvp);
  free2float(pbdir->fdvs);
  free2float(pbdir->fdrho);
  free1float(pbdir->topo);
  
  free1float(pbdir->xi);
  free1float(pbdir->wi);
  free2float(pbdir->dlag);
  free2int(pbdir->map1);
  free2int(pbdir->map2);
  free1float(pbdir->wlt);
  free2float(pbdir->rho);
  free2float(pbdir->vp);
  free2float(pbdir->vs);
  free2float(pbdir->c11);
  free2float(pbdir->c13);
  free2float(pbdir->c33);
  free2float(pbdir->c55);
  free2float(pbdir->Mz);
  free2float(pbdir->Mx);
  free4float(pbdir->Je);
  free4float(pbdir->xi_z);
  free4float(pbdir->xi_x);
  free4float(pbdir->eta_z);
  free4float(pbdir->eta_x);
  free4float(pbdir->coord);
  free2float(pbdir->tmpz1);
  free2float(pbdir->tmpx1);
  free2float(pbdir->tmpz2);
  free2float(pbdir->tmpx2);
  free1float(pbdir->w1);
  free1float(pbdir->w2);

}
