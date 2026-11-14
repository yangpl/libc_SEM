/* Forward evaluation of a saved joint log(Vp),log(Vs) model, without a lossy
   SEM -> regular grid -> SEM round trip. Benchmark driver, not a new file format. */
#include <mpi.h>
#include "cstd.h"
#include "sem2d.h"
int iproc, nproc, ierr;
void sim_init(acq_t*,sim_t*); void sim_close(sim_t*);
void acq_init(acq_t*,sim_t*); void acq_close(acq_t*,sim_t*);
void mesh_init(acq_t*,sim_t*); void mesh_proj(acq_t*,sim_t*,int,float**,float**);
void do_modeling(sim_t*,acq_t*);
int main(int argc,char **argv)
{
  sim_t s={0}; acq_t a={0}; char *model=NULL;
  MPI_Init(&argc,&argv); MPI_Comm_rank(MPI_COMM_WORLD,&iproc);
  MPI_Comm_size(MPI_COMM_WORLD,&nproc); initargs(argc,argv);
  sim_init(&a,&s); acq_init(&a,&s); mesh_init(&a,&s);
  mesh_proj(&a,&s,1,s.fdrho,s.rho); mesh_proj(&a,&s,1,s.fdvp,s.vp);
  mesh_proj(&a,&s,1,s.fdvs,s.vs);
  if(!getparstring("sem_model",&model)) err("must supply sem_model (log Vp,Vs)");
  FILE *fp=fopen(model,"rb"); if(!fp) err("cannot open sem_model");
  float **fields[]={s.vp,s.vs};
  for(int k=0;k<2;k++) {
    if(fread(fields[k][0],sizeof(float),s.ng12,fp)!=(size_t)s.ng12)
      err("short sem_model");
    for(int i=0;i<s.ng12;i++) fields[k][0][i]=expf(fields[k][0][i]);
  }
  if(fgetc(fp)!=EOF) err("sem_model must contain exactly two parameter blocks");
  fclose(fp); do_modeling(&s,&a); acq_close(&a,&s); sim_close(&s);
  MPI_Finalize(); return 0;
}
