/* Analytic normal-incidence P/S pulse, using the production spatial/time/ABC
   operators. Only initial conditions differ from the main forward executable. */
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
void timestepping_correction(sim_t*,int,int); void apply_abc(sim_t*,int);
void computing_box_init(acq_t*,sim_t*,int); void computing_box_close(sim_t*,int);

int main(int argc,char **argv)
{
  sim_t s={0}; acq_t a={0}; int shear=0;
  initargs(argc,argv); getparint("shear",&shear);
  sim_init(&a,&s); acq_init(&a,&s); mesh_init(&a,&s);
  mesh_proj(&a,&s,1,s.fdrho,s.rho); mesh_proj(&a,&s,1,s.fdvp,s.vp);
  mesh_proj(&a,&s,1,s.fdvs,s.vs); setup_rho_cij(&s); examine_dt_dx(&a,&s);
  mass_matrix_init(&s); mass_matrix_abc(&s); mass_matrix_inverse(&s);
  computing_box_init(&a,&s,0); timestepping_init(&s,0);
  double c=shear?s.vs[0][0]:s.vp[0][0], center=240., width=40.;
  float **u=shear?s.fwd_ux:s.fwd_uz, **v=shear?s.fwd_vx:s.fwd_vz;
  for(int j=0;j<s.ng2;j++) for(int i=0;i<s.ng1;i++) {
    int e=MIN(i/s.N,s.ne1-1), k=i-e*s.N;
    double z=a.zmin+(e+.5*(s.xi[k]+1))*(a.zmax-a.zmin)/s.ne1;
    double incident=exp(-.5*pow((z-center)/width,2));
    double reflected=s.freesurf?exp(-.5*pow((z+center)/width,2)):0;
    u[j][i]=incident+reflected;
    v[j][i]=c/(width*width)*(-(z-center)*incident+(z+center)*reflected);
  }
  FILE *surface=fopen("surface.txt","w");
  if(!surface) err("cannot open surface.txt");
  for(int it=0;it<s.nt;it++) {
    timestepping_prediction(&s,it,0); timestepping_resolution(&s,it,0);
    apply_abc(&s,0); timestepping_correction(&s,it,0);
    fprintf(surface,"%.9g %.9g\n",(it+1)*(double)s.dt,u[s.ng2/2][0]);
  }
  fclose(surface);
  FILE *fp=fopen("profile.txt","w");
  if(!fp) err("cannot open profile.txt");
  for(int i=0;i<s.ng1;i++) {
    int e=MIN(i/s.N,s.ne1-1), k=i-e*s.N;
    double z=a.zmin+(e+.5*(s.xi[k]+1))*(a.zmax-a.zmin)/s.ne1;
    double incident=exp(-.5*pow((z-center+c*s.nt*s.dt)/width,2));
    double reflected=s.freesurf?exp(-.5*pow((z+center-c*s.nt*s.dt)/width,2)):0;
    fprintf(fp,"%.9g %.9g %.9g %.9g\n",z,u[s.ng2/2][i],incident+reflected,
            shear?s.fwd_uz[s.ng2/2][i]:s.fwd_ux[s.ng2/2][i]);
  }
  fclose(fp); timestepping_close(&s,0); computing_box_close(&s,0);
  acq_close(&a,&s); sim_close(&s);
  return 0;
}
