#include "cstd.h"
#include "sem2d.h"
#include "mpi_info.h"

void gll_init(int N, int ne1, int ne2, float *xi, float *wi, float **dlag, int **map1, int **map2);

static void load_topography(sim_t *sim, const char *topofile, float xmin, float xmax)
{
  FILE *fp;
  int nline, i, j;
  float *xtopo, *ztopo;
  float ztmp, xtmp;
  char line[1024];

  fp = fopen(topofile, "r");
  if(fp == NULL) err("cannot open topofile = %s", topofile);

  nline = 0;
  while(fgets(line, sizeof(line), fp) != NULL) {
    if(sscanf(line, "%f %f", &ztmp, &xtmp) == 2) nline++;
  }
  if(nline < 2) {
    fclose(fp);
    err("topofile = %s must contain at least two z x pairs", topofile);
  }
  rewind(fp);

  xtopo = alloc1float(nline);
  ztopo = alloc1float(nline);
  i = 0;
  while(fgets(line, sizeof(line), fp) != NULL) {
    if(sscanf(line, "%f %f", &ztopo[i], &xtopo[i]) == 2) {
      i++;
      if(i == nline) break;
    }
  }
  if(i != nline) {
    fclose(fp);
    free1float(xtopo);
    free1float(ztopo);
    err("error reading topofile = %s", topofile);
  }
  fclose(fp);

  for(i = 0; i < nline - 1; i++) {
    for(j = i + 1; j < nline; j++) {
      if(xtopo[i] > xtopo[j]) {
        float tmp;
        tmp = xtopo[i]; xtopo[i] = xtopo[j]; xtopo[j] = tmp;
        tmp = ztopo[i]; ztopo[i] = ztopo[j]; ztopo[j] = tmp;
      }
    }
  }

  for(i = 0; i <= sim->ne2; i++) {
    float x0 = xmin + (xmax - xmin) * i / sim->ne2;

    if(x0 <= xtopo[0]) {
      sim->topo[i] = ztopo[0];
    } else if(x0 >= xtopo[nline - 1]) {
      sim->topo[i] = ztopo[nline - 1];
    } else {
      for(j = 0; j < nline - 1; j++) {
        if(x0 <= xtopo[j + 1]) {
          float w = (x0 - xtopo[j]) / (xtopo[j + 1] - xtopo[j]);
          sim->topo[i] = (1.f - w) * ztopo[j] + w * ztopo[j + 1];
          break;
        }
      }
    }
  }

  free1float(xtopo);
  free1float(ztopo);
}

void sim_init(acq_t *acq, sim_t *sim)
{
  char *wltfile,*topofile,*vpfile,*vsfile,*rhofile;
  FILE *fp;
  float xmin, xmax;
  
  if(!getparint("N", &sim->N)) sim->N = 4;//N-th order of lagrange polynomial, N+1 points
  if(!getparint("ne1", &sim->ne1)) sim->ne1 = 60; //number of elements in 1st dimension
  if(!getparint("ne2", &sim->ne2)) sim->ne2 = 64; //number of elements in 2nd dimension
  if(!getparfloat("dt",&sim->dt)) sim->dt = 0.001;//temporal sampling
  if(!getparint("nt", &sim->nt)) sim->nt = 600;   //total number of time steps
  if(!getparfloat("cflmax",&sim->cflmax)) sim->cflmax = 0.4; //maximum value for CFL condition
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
  if(!getparfloat("xmin", &xmin)) xmin = 0.f;
  if(!getparfloat("xmax", &xmax)) xmax = xmin + (sim->n2 - 1) * sim->d2;

  if(!getparstring("wltfile",&wltfile)) err("mute give wltfile =  ");
  if(!(getparstring("vpfile",&vpfile))) err("must give vpfile =  ");
  if(!(getparstring("vsfile",&vsfile))) err("must give vsfile =  ");
  if(!(getparstring("rhofile",&rhofile))) err("must give rhofile =  ");
  if(!(getparstring("topofile",&topofile))) err("must give topofile =  ");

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

  load_topography(sim, topofile, xmin, xmax);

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
