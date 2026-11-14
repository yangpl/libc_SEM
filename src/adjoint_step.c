/* Discrete reverse of the drift-kick-drift time step.
 * Forward: uh=u+h*v/2; a=D^-1(f-K*uh-C*v);
 *          vn=v+h*a; un=uh+h*vn/2, where D=M+h*diag(C*1)/2.
 * adj_u and adj_v hold Euclidean derivatives, not physical wavefields.
 */
#include "cstd.h"
#include "sem2d.h"

void timestepping_resolution(sim_t*,int,int);
void apply_abc(sim_t*,int);
void build_gradient_rho(acq_t*,sim_t*,float**,int);
void build_gradient_cij(acq_t*,sim_t*,float**,float**,float**,float**,int);

static void boundary_gradient(sim_t *s, int e1, int e2, int g1, int g2,
                              int horizontal, float **grho, float **gvp, float **gvs)
{
  int i1=s->map1[e1][g1], i2=s->map2[e2][g2];
  /* Match the forward boundary implementation, including its corner rule. */
  if(horizontal ? (i2==0 || i2==s->ng2-1) : (i1==0 || i1==s->ng1-1)) return;
  float jac=s->Je[e2][e1][g2][g1], dz,dx;
  if(horizontal){
    dz=-s->xi_x[e2][e1][g2][g1]*jac;
    dx= s->xi_z[e2][e1][g2][g1]*jac;
  }else{
    dz= s->eta_x[e2][e1][g2][g1]*jac;
    dx=-s->eta_z[e2][e1][g2][g1]*jac;
  }
  float edge=sqrtf(dx*dx+dz*dz), nz=dx/edge, nx=-dz/edge;
  float w=s->dr*edge*s->wi[horizontal ? g2 : g1];
  float qz=s->adj_uz[i2][i1], qx=s->adj_ux[i2][i1];
  float vz=s->fwd_vz[i2][i1], vx=s->fwd_vx[i2][i1];
  float az=s->fwd_az[i2][i1], ax=s->fwd_ax[i2][i1];
  /* The first terms differentiate C*v; the others differentiate D. */
  float normal=(qz*nz+qx*nx)*(vz*nz+vx*nx)
    +.5f*s->dt*(qz*az*nz+qx*ax*nx)*(nz+nx);
  float total=qz*vz+qx*vx+.5f*s->dt*(qz*az+qx*ax);
  float tangent=total-normal;
  grho[i2][i1] -= w*(s->vp[i2][i1]*normal+s->vs[i2][i1]*tangent);
  gvp[i2][i1] -= w*s->rho[i2][i1]*normal;
  gvs[i2][i1] -= w*s->rho[i2][i1]*tangent;
}

void adjoint_step(sim_t *s, int it, float **qz, float **qx, int integrate,
                  float **grho, float **gc11, float **gc13, float **gc33,
                  float **gc55, float **gvp, float **gvs)
{
  float **lu_z=s->adj_uz, **lu_x=s->adj_ux;
  float **lv_z=s->adj_vz, **lv_x=s->adj_vx;
  int lo1=s->ie1min_fwd[it]*s->N, hi1=(s->ie1max_fwd[it]+1)*s->N;
  int lo2=s->ie2min_fwd[it]*s->N, hi2=(s->ie2max_fwd[it]+1)*s->N;
  memset(qz[0],0,s->ng12*sizeof(float)); memset(qx[0],0,s->ng12*sizeof(float));
  for(int j=lo2;j<=hi2;j++) for(int i=lo1;i<=hi1;i++){
    lv_z[j][i] += .5f*s->dt*lu_z[j][i];
    lv_x[j][i] += .5f*s->dt*lu_x[j][i];
    qz[j][i]=s->dt*s->Mz[j][i]*lv_z[j][i];
    qx[j][i]=s->dt*s->Mx[j][i]*lv_x[j][i];
  }

  /* K is symmetric for the assembled forward elements. Use exactly that
     element set, not a second independently moving adjoint box. */
  int *amin1=s->ie1min_adj,*amax1=s->ie1max_adj;
  int *amin2=s->ie2min_adj,*amax2=s->ie2max_adj;
  s->ie1min_adj=s->ie1min_fwd; s->ie1max_adj=s->ie1max_fwd;
  s->ie2min_adj=s->ie2min_fwd; s->ie2max_adj=s->ie2max_fwd;
  s->adj_uz=qz; s->adj_ux=qx;
  if(integrate){
    build_gradient_rho(NULL,s,grho,it);
    build_gradient_cij(NULL,s,gc11,gc13,gc33,gc55,it);
    for(int e=0;e<s->ne2;e++) for(int g=0;g<=s->N;g++){
      if(!s->freesurf) boundary_gradient(s,0,e,0,g,1,grho,gvp,gvs);
      boundary_gradient(s,s->ne1-1,e,s->N,g,1,grho,gvp,gvs);
    }
    for(int e=0;e<s->ne1;e++) for(int g=0;g<=s->N;g++){
      boundary_gradient(s,e,0,g,0,0,grho,gvp,gvs);
      boundary_gradient(s,e,s->ne2-1,g,s->N,0,grho,gvp,gvs);
    }
  }
  timestepping_resolution(s,it,1); /* adj_a = -K*q */
  for(int j=0;j<s->ng2;j++) for(int i=0;i<s->ng1;i++){
    lu_z[j][i] += s->adj_az[j][i];
    lu_x[j][i] += s->adj_ax[j][i];
  }
  memset(s->adj_az[0],0,s->ng12*sizeof(float));
  memset(s->adj_ax[0],0,s->ng12*sizeof(float));
  s->adj_vz=qz; s->adj_vx=qx;
  apply_abc(s,1); /* C is symmetric: adj_a = -C*q */
  for(int j=0;j<s->ng2;j++) for(int i=0;i<s->ng1;i++){
    lv_z[j][i] += s->adj_az[j][i];
    lv_x[j][i] += s->adj_ax[j][i];
  }
  for(int j=lo2;j<=hi2;j++) for(int i=lo1;i<=hi1;i++){
    lv_z[j][i] += .5f*s->dt*lu_z[j][i];
    lv_x[j][i] += .5f*s->dt*lu_x[j][i];
  }
  s->adj_uz=lu_z; s->adj_ux=lu_x; s->adj_vz=lv_z; s->adj_vx=lv_x;
  s->ie1min_adj=amin1; s->ie1max_adj=amax1;
  s->ie2min_adj=amin2; s->ie2max_adj=amax2;
}
