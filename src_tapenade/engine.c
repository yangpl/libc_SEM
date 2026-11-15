/* Allocation and passive survey preparation. All derivatives and time-loop
 * checkpoint actions are inside the single generated sem_objective_b call. */
#include "cstd.h"
#include "engine.h"
#include "generated/sem_objective_ad.h"
#include "generated/sem_primal.h"
void lagrange_interp(float *, float, float *, int);

void engine_init(engine_t *e, acq_t *a, sim_t *s)
{
  memset(e,0,sizeof(*e));
  e->n=s->ng12; e->p=(s->N+1)*(s->N+1); e->nr=a->nrec;
  int n=e->n,p=e->p,m=MAX(n,p),q=s->N+1;
  e->shot.nsrc=a->nsrc;
  e->shot.source_w1=alloc1float(a->nsrc*q);
  e->shot.source_w2=alloc1float(a->nsrc*q);
  for(int i=0;i<a->nsrc;i++){
    lagrange_interp(e->shot.source_w1+i*q,s->xis1[i],s->xi,s->N);
    lagrange_interp(e->shot.source_w2+i*q,s->xis2[i],s->xi,s->N);
  }
  e->rec_node=alloc1int(a->nrec*p);
  e->rec_weight=alloc1float(a->nrec*p);
  for(int r=0;r<a->nrec;r++){
    lagrange_interp(s->w1,s->xir1[r],s->xi,s->N);
    lagrange_interp(s->w2,s->xir2[r],s->xi,s->N);
    for(int j=0;j<q;j++) for(int i=0;i<q;i++){
      int k=r*p+j*q+i;
      e->rec_node[k]=s->map2[s->ier2[r]][j]*s->ng1+s->map1[s->ier1[r]][i];
      e->rec_weight[k]=s->w1[i]*s->w2[j];
    }
  }
  /* c11,c13,c33,c55,Mz,Mx,u_z,u_x,v_z,v_x,a_z,a_x,tmp{z1,z2,x1,x2}. */
  e->work=alloc2float(m,16); e->work_b=alloc2float(m,16);
  memset(e->work[0],0,16*m*sizeof(float));
  memset(e->work_b[0],0,16*m*sizeof(float));
  e->dobs_z=alloc2float(s->nt,a->nrec);
  e->dobs_x=alloc2float(s->nt,a->nrec);
  memset(e->dobs_z[0],0,s->nt*a->nrec*sizeof(float));
  memset(e->dobs_x[0],0,s->nt*a->nrec*sizeof(float));
}

void engine_close(engine_t *e)
{
  free1float(e->shot.source_w1); free1float(e->shot.source_w2);
  free1int(e->rec_node); free1float(e->rec_weight);
  free2float(e->work); free2float(e->work_b);
  free2float(e->dobs_z); free2float(e->dobs_x);
  memset(e,0,sizeof(*e));
}

/* Used only by ordinary forward modelling; the AD objective owns its own loop. */
void engine_step(engine_t *e, sim_t *s, int it)
{
  float **w=e->work;
  sem_step(e->n,e->p,s,&e->shot,it,s->rho[0],s->vp[0],s->vs[0],
    s->c11[0],s->c13[0],s->c33[0],s->c55[0],s->Mz[0],s->Mx[0],
    s->fwd_uz[0],s->fwd_ux[0],s->fwd_vz[0],s->fwd_vx[0],s->fwd_az[0],s->fwd_ax[0],
    w[12],w[13],w[14],w[15]);
}

double engine_objective(engine_t *e, acq_t *a, sim_t *s, int gradient,
                         float *gvp, float *gvs)
{
  float **w=e->work,**b=e->work_b;
  double cost=0,seed=1,unused=0;
  /* Reverse AD may discard the returned primal value. Evaluate the identical
     primal explicitly; it also provides an objective-only path for FD tests. */
  sem_objective(&cost,e->n,e->p,e->nr,s->nt,s->nc,s,&e->shot,e->rec_node,e->rec_weight,
    e->dobs_z[0],e->dobs_x[0],a->wdat[0],s->rho[0],s->vp[0],s->vs[0],
    w[0],w[1],w[2],w[3],w[4],w[5],w[6],w[7],w[8],w[9],w[10],w[11],w[12],w[13],w[14],w[15]);
  if(gradient){
    sem_objective_b(&unused,&seed,e->n,e->p,e->nr,s->nt,s->nc,s,&e->shot,
      e->rec_node,e->rec_weight,e->dobs_z[0],e->dobs_x[0],a->wdat[0],
      s->rho[0],s->vp[0],gvp,s->vs[0],gvs,
      w[0],b[0],w[1],b[1],w[2],b[2],w[3],b[3],w[4],b[4],w[5],b[5],
      w[6],b[6],w[7],b[7],w[8],b[8],w[9],b[9],w[10],b[10],w[11],b[11],
      w[12],b[12],w[13],b[13],w[14],b[14],w[15],b[15]);
  }
  return cost;
}
