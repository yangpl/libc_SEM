/* Entire per-shot weighted least-squares objective differentiated by Tapenade.
 * The optimizer, MPI collectives, geometry and disk I/O live outside this file.
 * All evolving arrays have explicit extents for complete AD checkpoints. */
#include "generated/sem_primal.h"

void sem_material(int n, sim_t *sim, float rho[n], float vp[n], float vs[n],
  float c11[n], float c13[n], float c33[n], float c55[n], float Mz[n], float Mx[n]);

/* Put propagation and data sampling in one call: every checkpoint replay
 * reconstructs the receiver residual before its reverse is evaluated. */
void misfit_step(double *fcost, int n, int p, int nr, int nt,
  sim_t *sim, shot_t *acq, int it, int rec_node[nr*p], float rec_weight[nr*p],
  float dobs_z[nr*nt], float dobs_x[nr*nt], float weight[nr*nt],
  float rho[n], float vp[n], float vs[n],
  float c11[n], float c13[n], float c33[n], float c55[n], float Mz[n], float Mx[n],
  float uz[n], float ux[n], float vz[n], float vx[n], float az[n], float ax[n],
  float tmpz1[p], float tmpz2[p], float tmpx1[p], float tmpx2[p])
{
  sem_step(n,p,sim,acq,it,rho,vp,vs,c11,c13,c33,c55,Mz,Mx,
           uz,ux,vz,vx,az,ax,tmpz1,tmpz2,tmpx1,tmpx2);
  for(int r=0;r<nr;r++) {
    float z=0.f, x=0.f;
    for(int j=0;j<p;j++) {
      int k=r*p+j;
      z+=rec_weight[k]*uz[rec_node[k]];
      x+=rec_weight[k]*ux[rec_node[k]];
    }
    if(sim->idat_vz) {
      float residual=(z-dobs_z[r*nt+it])*weight[r*nt+it];
      *fcost+=0.5*(double)residual*residual;
    }
    if(sim->idat_vx) {
      float residual=(x-dobs_x[r*nt+it])*weight[r*nt+it];
      *fcost+=0.5*(double)residual*residual;
    }
  }
}

void sem_objective(double *fcost, int n, int p, int nr, int nt, int nsnap,
  sim_t *sim, shot_t *acq, int rec_node[nr*p], float rec_weight[nr*p],
  float dobs_z[nr*nt], float dobs_x[nr*nt], float weight[nr*nt],
  float rho[n], float vp[n], float vs[n],
  float c11[n], float c13[n], float c33[n], float c55[n], float Mz[n], float Mx[n],
  float uz[n], float ux[n], float vz[n], float vx[n], float az[n], float ax[n],
  float tmpz1[p], float tmpz2[p], float tmpx1[p], float tmpx2[p])
{
  sem_material(n,sim,rho,vp,vs,c11,c13,c33,c55,Mz,Mx);
  for(int j=0;j<n;j++) { uz[j]=0; ux[j]=0; vz[j]=0; vx[j]=0; az[j]=0; ax[j]=0; }
  for(int j=0;j<p;j++) { tmpz1[j]=0; tmpz2[j]=0; tmpx1[j]=0; tmpx2[j]=0; }
  *fcost=0.;
  (void)nsnap;
  int it;
  /* $AD BINOMIAL-CKP nt nsnap 0 */
  for(it=0;it<nt;it++) {
    misfit_step(fcost,n,p,nr,nt,sim,acq,it,rec_node,rec_weight,dobs_z,dobs_x,weight,
      rho,vp,vs,c11,c13,c33,c55,Mz,Mx,uz,ux,vz,vx,az,ax,tmpz1,tmpz2,tmpx1,tmpx2);
  }
}
