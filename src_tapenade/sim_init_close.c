#include "cstd.h"
#include "sem2d.h"
#include "mpi_info.h"

void gll_init(int N, int ne1, int ne2, float *xi, float *wi, float **dlag, int **map1, int **map2);

/* Read z x samples without altering the input. The mesh uses a piecewise
   linear surface sampled at the horizontal element boundaries. */
static void read_topography(const char *path, acq_t *a, sim_t *s)
{
  FILE *fp=fopen(path,"r");
  if(!fp) err("cannot read topofile = %s",path);
  int n=0,capacity=64,line=0;
  float *z=alloc1float(capacity),*x=alloc1float(capacity);
  char buffer[1024],extra;
  while(fgets(buffer,sizeof(buffer),fp)){
    float zz,xx; char *p=buffer;
    line++;
    while(*p==' ' || *p=='\t' || *p=='\r' || *p=='\n') p++;
    if(!*p || *p=='#') continue;
    if(sscanf(p,"%f %f %c",&zz,&xx,&extra)!=2 || !isfinite(zz) || !isfinite(xx))
      err("topofile line %d must contain two finite values: z x",line);
    if(n && xx<=x[n-1]) err("topofile x coordinates must be strictly increasing");
    if(zz<a->zmin || zz>=a->zmax)
      err("topography must satisfy zmin <= z < zmax (line %d)",line);
    if(n==capacity){
      capacity*=2;
      float *newz=realloc(z,capacity*sizeof(float));
      if(!newz) err("cannot allocate topography samples");
      z=newz;
      float *newx=realloc(x,capacity*sizeof(float));
      if(!newx) err("cannot allocate topography samples");
      x=newx;
    }
    z[n]=zz; x[n++]=xx;
  }
  if(ferror(fp)) err("error reading topofile = %s",path);
  fclose(fp);
  if(n<2 || x[0]>a->xmin || x[n-1]<a->xmax)
    err("topofile needs at least two samples covering [xmin,xmax]");
  for(int e=0,k=0;e<=s->ne2;e++){
    double xx=a->xmin+((double)a->xmax-a->xmin)*e/s->ne2;
    while(k<n-2 && x[k+1]<xx) k++;
    double t=(xx-x[k])/(x[k+1]-x[k]);
    s->topo[e]=(1-t)*z[k]+t*z[k+1];
  }
  free1float(z); free1float(x);
}

void sim_init(acq_t *acq, sim_t *sim)
{
  char *wltfile,*topofile,*vpfile,*vsfile,*rhofile;
  int topography=0;
  FILE *fp;
  
  if(!getparint("N", &sim->N)) sim->N = 4;//N-th order of lagrange polynomial, N+1 points
  if(!getparint("ne1", &sim->ne1)) sim->ne1 = 60; //number of elements in 1st dimension
  if(!getparint("ne2", &sim->ne2)) sim->ne2 = 64; //number of elements in 2nd dimension
  if(!getparfloat("dt",&sim->dt)) sim->dt = 0.001;//temporal sampling
  if(!getparint("nt", &sim->nt)) sim->nt = 600;   //total number of time steps
  if(!getparfloat("cflmax",&sim->cflmax)) sim->cflmax = 0.4; //maximum value for CFL condition
  if(!getparint("computing_box", &sim->computing_box)) sim->computing_box = 0;
  if(!getparint("freesurf", &sim->freesurf)) sim->freesurf = 1;//free surface on for modeling, FWI
  if(!getparint("idat_vz", &sim->idat_vz)) sim->idat_vz = 1;//extract data vz
  if(!getparint("idat_vx", &sim->idat_vx)) sim->idat_vx = 1;//extract data vx
  if(!getparint("isrc_vz", &sim->isrc_vz)) sim->isrc_vz = 1;//inject point force vz 
  if(!getparint("isrc_vx", &sim->isrc_vx)) sim->isrc_vx = 0;//inject point force vx
  if(!getparfloat("mzz", &sim->mzz)) sim->mzz = 0;//moment tensor mzz
  if(!getparfloat("mxx", &sim->mxx)) sim->mxx = 0;//moment tensor mxx
  if(!getparfloat("mzx", &sim->mzx)) sim->mzx = 0;//moment tensor mzx
  if(!getparint("isrc_mzz", &sim->isrc_mzz)) sim->isrc_mzz = 0;//1 = inject, 0 = not inject mzz
  if(!getparint("isrc_mxx", &sim->isrc_mxx)) sim->isrc_mxx = 0;//1 = inject, 0 = not inject mxx
  if(!getparint("isrc_mzx", &sim->isrc_mzx)) sim->isrc_mzx = 0;//1 = inject, 0 = not inject mzx
  if(!getparint("n1", &sim->n1)) err("must give n1 =  for FD grid");
  if(!getparint("n2", &sim->n2)) err("must give n2 =  for FD grid");
  if(!getparfloat("d1", &sim->d1)) err("must give d1 =  for FD grid"); 
  if(!getparfloat("d2", &sim->d2)) err("must give d2 =  for FD grid");
  if(!getparfloat("freqmax", &sim->freqmax)) err("must give freqmax =  for wavelet");

  if(sim->nt < 1 || sim->N < 2 || sim->N > 6 || sim->ne1 < 1 || sim->ne2 < 1 ||
     sim->n1 < 2 || sim->n2 < 2 || sim->dt <= 0 || sim->d1 <= 0 || sim->d2 <= 0)
    err("invalid time/grid dimensions, spacing or polynomial order (supported N=2..6)");
  /* The domain must be known before building/outputting the flat surface. */
  if(!getparfloat("zmin", &acq->zmin)) acq->zmin = 0;
  if(!getparfloat("zmax", &acq->zmax)) acq->zmax = acq->zmin+(sim->n1-1)*sim->d1;
  if(!getparfloat("xmin", &acq->xmin)) acq->xmin = 0;
  if(!getparfloat("xmax", &acq->xmax)) acq->xmax = acq->xmin+(sim->n2-1)*sim->d2;
  if(acq->xmax <= acq->xmin || acq->zmax <= acq->zmin) err("invalid domain extent");

  if(!getparstring("wltfile",&wltfile)) err("mute give wltfile =  ");
  if(!(getparstring("vpfile",&vpfile))) err("must give vpfile =  ");
  if(!(getparstring("vsfile",&vsfile))) err("must give vsfile =  ");
  if(!(getparstring("rhofile",&rhofile))) err("must give rhofile =  ");
  if(!(getparstring("topofile",&topofile))) err("must give topofile =  ");
  getparint("topography",&topography);
  if(topography!=0 && topography!=1) err("topography must be 0 or 1");
  if(topography && (!sim->freesurf || sim->computing_box))
    err("topography=1 requires freesurf=1 computing_box=0");

  sim->ng1 = sim->ne1*sim->N+1; //global number of degree of freedom
  sim->ng2 = sim->ne2*sim->N+1; //global number of degree of freedom
  sim->ng12 = sim->ng1*sim->ng2;
  sim->n12 = sim->n1*sim->n2;
  if(iproc == 0){
    printf("N = %d\n", sim->N);
    printf("ne1 = %d\n", sim->ne1);
    printf("ne2 = %d\n", sim->ne2);
    printf("n1 = %d\n", sim->n1);
    printf("n2 = %d\n", sim->n2);
    printf("ng1 = %d\n", sim->ng1);
    printf("ng2 = %d\n", sim->ng2);
    printf("nt = %d\n", sim->nt);
    printf("dt = %g\n", sim->dt);
  }

  sim->fdvp = alloc2float(sim->n1, sim->n2);
  sim->fdvs = alloc2float(sim->n1, sim->n2);
  sim->fdrho = alloc2float(sim->n1, sim->n2);
  sim->xi = alloc1float(sim->N+1); //GLL points
  sim->wi = alloc1float(sim->N+1); //GLL weights
  sim->dlag = alloc2float(sim->N+1, sim->N+1); //derivatives of Lagrange polynomial
  sim->map1 = alloc2int(sim->N+1, sim->ne1);
  sim->map2 = alloc2int(sim->N+1, sim->ne2);
  sim->wlt = alloc1float(sim->nt); //source wavelet
  sim->rho = alloc2float(sim->ng1, sim->ng2);
  sim->vp = alloc2float(sim->ng1, sim->ng2);
  sim->vs = alloc2float(sim->ng1, sim->ng2);
  sim->c11 = alloc2float(sim->ng1, sim->ng2);
  sim->c13 = alloc2float(sim->ng1, sim->ng2);
  sim->c33 = alloc2float(sim->ng1, sim->ng2);
  sim->c55 = alloc2float(sim->ng1, sim->ng2);
  sim->Mz = alloc2float(sim->ng1, sim->ng2);
  sim->Mx = alloc2float(sim->ng1, sim->ng2);
  sim->Je = alloc4float(sim->N+1, sim->N+1, sim->ne1, sim->ne2);
  sim->xi_z = alloc4float(sim->N+1, sim->N+1, sim->ne1, sim->ne2);
  sim->xi_x = alloc4float(sim->N+1, sim->N+1, sim->ne1, sim->ne2);
  sim->eta_z = alloc4float(sim->N+1, sim->N+1, sim->ne1, sim->ne2);
  sim->eta_x = alloc4float(sim->N+1, sim->N+1, sim->ne1, sim->ne2);
  sim->coord = alloc4float(2, 4, sim->ne1, sim->ne2);
  sim->tmpz1 = alloc2float(sim->N+1, sim->N+1);
  sim->tmpx1 = alloc2float(sim->N+1, sim->N+1);
  sim->tmpz2 = alloc2float(sim->N+1, sim->N+1);
  sim->tmpx2 = alloc2float(sim->N+1, sim->N+1);
  sim->w1 = alloc1float(sim->N+1);
  sim->w2 = alloc1float(sim->N+1);
  sim->topo = alloc1float(sim->ne2+1);

  //GLL points, weights and the derivates of Lagrange polynomial
  gll_init(sim->N, sim->ne1, sim->ne2, sim->xi, sim->wi, sim->dlag, sim->map1, sim->map2);

  fp = fopen(wltfile,"rb");
  if(fp == NULL) err("cannot open wltfile = %s",wltfile);
  if(fread(sim->wlt,sizeof(float), sim->nt,fp) != sim->nt)
    err("error reading vsfile = %s",wltfile);
  fclose(fp);
  fp = fopen(vpfile,"rb");
  if(fp == NULL) err("cannot open vpfile = %s",vpfile);
  if(fread(sim->fdvp[0],sizeof(float),sim->n12,fp) != sim->n12)
    err("error reading vpfile = %s",vpfile);
  fclose(fp);
  fp = fopen(vsfile,"rb");
  if(fp == NULL) err("cannot open vsfile = %s",vsfile);
  if(fread(sim->fdvs[0],sizeof(float),sim->n12,fp) != sim->n12)
    err("error reading vsfile = %s",vsfile);
  fclose(fp);
  fp = fopen(rhofile,"rb");
  if(fp == NULL) err("cannot open rhofile = %s",rhofile);
  if(fread(sim->fdrho[0],sizeof(float),sim->n12,fp) != sim->n12)
    err("error reading rhofile = %s \n",rhofile);
  fclose(fp);

  if(topography){
    read_topography(topofile,acq,sim);
    if(iproc==0) printf("Topography read from %s (free surface)\n",topofile);
  }else{
    for(int ie2=0;ie2<=sim->ne2;ie2++) sim->topo[ie2]=acq->zmin;
  }
  /* Keep the legacy flat-output behavior only when topography is disabled. */
  if(!topography && iproc == 0){
    fp = fopen(topofile,"w");
    if(!fp) err("cannot write topofile = %s", topofile);
    for(int ie2 = 0; ie2 <= sim->ne2; ie2++) {
      float x0 = acq->xmin+(acq->xmax-acq->xmin)*ie2/sim->ne2;
      float z0 = sim->topo[ie2];
      fprintf(fp,"%f \t %f\n", z0, x0);
    }
    fclose(fp);
  }
    

}


void sim_close(sim_t *sim)
{
  free2float(sim->fdvp);
  free2float(sim->fdvs);
  free2float(sim->fdrho);
  free1float(sim->topo);
  
  free1float(sim->xi);
  free1float(sim->wi);
  free2float(sim->dlag);
  free2int(sim->map1);
  free2int(sim->map2);
  free1float(sim->wlt);
  free2float(sim->rho);
  free2float(sim->vp);
  free2float(sim->vs);
  free2float(sim->c11);
  free2float(sim->c13);
  free2float(sim->c33);
  free2float(sim->c55);
  free2float(sim->Mz);
  free2float(sim->Mx);
  free4float(sim->Je);
  free4float(sim->xi_z);
  free4float(sim->xi_x);
  free4float(sim->eta_z);
  free4float(sim->eta_x);
  free4float(sim->coord);
  free2float(sim->tmpz1);
  free2float(sim->tmpx1);
  free2float(sim->tmpz2);
  free2float(sim->tmpx2);
  free1float(sim->w1);
  free1float(sim->w2);

}
