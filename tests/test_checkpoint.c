/* Compare the production replay routine with full storage of all four fields. */
#include "cstd.h"
#include "sem2d.h"
int iproc=0, nproc=1, ierr=0;
void sim_init(acq_t*,sim_t*); void sim_close(sim_t*);
void acq_init(acq_t*,sim_t*); void acq_close(acq_t*,sim_t*);
void mesh_init(acq_t*,sim_t*); void mesh_proj(acq_t*,sim_t*,int,float**,float**);
void setup_rho_cij(sim_t*); void examine_dt_dx(acq_t*,sim_t*);
void mass_matrix_init(sim_t*); void mass_matrix_abc(sim_t*); void mass_matrix_inverse(sim_t*);
void timestepping_init(sim_t*,int); void timestepping_close(sim_t*,int);
void timestepping_prediction(sim_t*,int,int); void timestepping_resolution(sim_t*,int,int);
void timestepping_correction(sim_t*,int,int); void add_source(acq_t*,sim_t*,int); void apply_abc(sim_t*,int);
void computing_box_init(acq_t*,sim_t*,int); void computing_box_close(sim_t*,int);
void checkpoint_init(sim_t*); void checkpoint_close(sim_t*); void checkpoint_transfer(sim_t*,int,int);
void cp_binomial_redistribute(int*,int,int); int checkpoint_reconstruct(acq_t*,sim_t*,int);

static void copy_state(sim_t *s,float *p,int compare,int it)
{
  float **fields[]={s->fwd_uz,s->fwd_ux,s->fwd_vz,s->fwd_vx};
  for(int k=0;k<4;k++) {
    if(compare) {
      if(memcmp(p+k*s->ng12,fields[k][0],s->ng12*sizeof(float)))
        err("replay mismatch: nc=%d dr=%d it=%d component=%d",s->nc,s->dr,it,k);
    } else memcpy(p+k*s->ng12,fields[k][0],s->ng12*sizeof(float));
  }
}
int main(int argc,char **argv)
{
  sim_t s={0}; acq_t a={0}; initargs(argc,argv);
  sim_init(&a,&s); acq_init(&a,&s); mesh_init(&a,&s);
  mesh_proj(&a,&s,1,s.fdrho,s.rho); mesh_proj(&a,&s,1,s.fdvp,s.vp); mesh_proj(&a,&s,1,s.fdvs,s.vs);
  setup_rho_cij(&s); examine_dt_dx(&a,&s);
  mass_matrix_init(&s); mass_matrix_abc(&s); mass_matrix_inverse(&s);
  computing_box_init(&a,&s,0);
  float *reference=alloc1float(4*s.ng12*s.nt);
  int strides[]={1,2,5,8,160};
  for(int d=0;d<5;d++) {
    s.dr=strides[d]; int counts[]={1,3,8,s.nt/s.dr};
    for(int c=0;c<4;c++) {
      s.nc=MIN(counts[c],s.nt/s.dr); s.cpit=alloc1int(s.nc);
      cp_binomial_redistribute(s.cpit,s.nt/s.dr,s.nc); checkpoint_init(&s); timestepping_init(&s,0);
      int ic=0;
      for(int it=0;it<s.nt;it++) {
        copy_state(&s,reference+4*s.ng12*it,0,it);
        while(ic<s.nc && it==s.cpit[ic]*s.dr) checkpoint_transfer(&s,0,ic++);
        timestepping_prediction(&s,it,0); timestepping_resolution(&s,it,0);
        add_source(&a,&s,it); apply_abc(&s,0); timestepping_correction(&s,it,0);

      }
      for(int it=s.nt-s.dr;it>=0;it-=s.dr) {
        checkpoint_reconstruct(&a,&s,it);
        copy_state(&s,reference+4*s.ng12*it,1,it);
      }
      printf("PASS checkpoint replay: nc=%d dr=%d, all four fields bitwise identical\n",s.nc,s.dr);
      timestepping_close(&s,0); checkpoint_close(&s); free1int(s.cpit);
    }
  }
  free1float(reference); computing_box_close(&s,0); acq_close(&a,&s); sim_close(&s);
  return 0;
}
