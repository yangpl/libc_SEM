/* binomial checkpointing */
/*
  Copyright (c) Pengliang Yang, 2017, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com  

  Reference: 
  [1] Griewank, A. (1992). Achieving logarithmic growth of 
  temporal and spatial complexity in reverse automatic differentiation. 
  Optimization Methods and software, 1(1):35–54.
  [2] Griewank, A. and Walther, A. (2000). Algorithm 799: Revolve: 
  An implementation of checkpointing for the reverse or adjoint mode of 
  computational differentiation. ACM Trans. Math. Software, 26:19–45.
  [3] Symes, W. W. (2007). Reverse time migration with optimal checkpointing.
  Geophysics, 72(5):SM213–SM221.
  [4] P Yang, R Brossier, L Métivier, J Virieux, Wavefield reconstruction 
  in attenuating media: A checkpointing-assisted reverse-forward simulation 
  methodReverse-forward checkpointing, Geophysics, 2016
*/
#include "cstd.h"
#include "sem2d.h"

void cp_binomial_redistribute(int *p, int l, int c)
/*< checkpointing positioning based on binomial law >*/
{
  int r,i,j,beta0,beta1,beta2,beta3,beta4,beta5,ds;

  if(l < 1 || c < 1) err("checkpoint schedule requires l >= 1 and c >= 1");

  /* Near the end of replay there can be more slots than time samples.
     Duplicate the last state in the remaining slots. */
  if(c >= l){
    for(i = 0; i<c; i++) p[i] = MIN(i, l-1);
    return;
  }

  p[0] = 0;
  if(c >= 2){//more than 1 checkpoints including cpit[ic]
    //given l and c, determine r: beta(c,r-1)< l  <=  beta(c,r) 
    r = 0;
    beta0 = 1;
    while(beta0<l){
      r = r+1; 
      beta0 = beta0*(r+c)/r;
    }
    for(i = 0; i<c-1; i++){
      //beta0 = beta(c-i,r)
      beta0 = 1; ds = c-i;
      for(j = 1; j <= r; j++) beta0 = beta0*(ds+j)/j;

      //beta1 = beta(c-i,r-1)
      beta1 = beta0*r/(ds+r);

      //beta5 = beta(c-i-1,r-1)
      beta5 = 1;
      if(ds>1) {beta5 = beta1*ds/(ds+r-1);}

      //beta2 = beta(c-i-2,r-1)
      if(ds == 1) {
	beta2 = 0;
      }else if (ds>2) {
	beta2 = beta5*(ds-1)/(ds+r-2);
      }else{
	beta2 = 1;
      }

      //beta3 = beta(c-i,r-2)
      beta3 = beta5*(r-1)/ds;

      //beta4 = beta(c-i-3,r)
      if(ds<3) {
	beta4 = 0;
      } else if(ds>3){
	beta4 = beta2*(ds-2)/r;
      }else{
	beta4 = 1;
      }

      if(l <= beta1+beta2+p[i]) {
	p[i+1] = p[i]+beta3;
      }else if (l >= beta0-beta4+p[i]) {
	p[i+1] = p[i]+beta1;
      } else{
	p[i+1] = l-beta5-beta2;
      }
    }
  }
}

int cp_steps(int nt,int nc,int *levels)
/*< get how many levels it performs in checkpointing scheme >*/
{
  int cpsteps,r,beta;

  if (nc < 1 || nc > nt) err("input errror: 1 <= nc <= nt"); 

  r = 0;
  beta = 1;
  while (beta < nt) {
    r += 1;
    beta = beta*(r + nc)/r;
  }
  cpsteps = r*nt-beta*r/(nc+1);
  *levels = r;

  return cpsteps;
}


void checkpoint_init(sim_t *sim)
/*< allocate and initialize memory units for checkpoints >*/
{
  sim->cp_uz = alloc3float(sim->ng1, sim->ng2, sim->nc);
  sim->cp_ux = alloc3float(sim->ng1, sim->ng2, sim->nc);
  sim->cp_vz = alloc3float(sim->ng1, sim->ng2, sim->nc);
  sim->cp_vx = alloc3float(sim->ng1, sim->ng2, sim->nc);
}

void checkpoint_close(sim_t *sim)
/*< free memory units for checkpoints >*/
{
  free3float(sim->cp_uz);
  free3float(sim->cp_ux);
  free3float(sim->cp_vz);
  free3float(sim->cp_vx);
}

void checkpoint_transfer(sim_t *sim, int c2w, int ic)
/*< transfer checkpoint to wavefield or vice verse >*/
{
  if(ic < 0 || ic >= sim->nc) err("checkpoint index out of range: %d", ic);
  if(c2w){//checkpoint to wavefield
    memcpy(&sim->fwd_uz[0][0], &sim->cp_uz[ic][0][0], sim->ng12*sizeof(float));
    memcpy(&sim->fwd_ux[0][0], &sim->cp_ux[ic][0][0], sim->ng12*sizeof(float));
    memcpy(&sim->fwd_vz[0][0], &sim->cp_vz[ic][0][0], sim->ng12*sizeof(float));
    memcpy(&sim->fwd_vx[0][0], &sim->cp_vx[ic][0][0], sim->ng12*sizeof(float));
  }else{//wavefield to checkpoint
    memcpy(&sim->cp_uz[ic][0][0], &sim->fwd_uz[0][0], sim->ng12*sizeof(float));
    memcpy(&sim->cp_ux[ic][0][0], &sim->fwd_ux[0][0], sim->ng12*sizeof(float));
    memcpy(&sim->cp_vz[ic][0][0], &sim->fwd_vz[0][0], sim->ng12*sizeof(float));
    memcpy(&sim->cp_vx[ic][0][0], &sim->fwd_vx[0][0], sim->ng12*sizeof(float));
  }

}

void timestepping_prediction(sim_t *sim, int it, int adj);
void timestepping_resolution(sim_t *sim, int it, int adj);
void timestepping_correction(sim_t *sim, int it, int adj);
void add_source(acq_t *acq, sim_t *sim, int it);
void apply_abc(sim_t *sim, int adj);

int checkpoint_reconstruct(acq_t *acq, sim_t *sim, int it)
/*< restore the pre-step (u,v) state at it, visiting targets in reverse order >*/
{
  int ic = sim->nc-1, i, itt, offset, l, c, steps = 0;
  if(it < 0 || it >= sim->nt || it%sim->dr != 0)
    err("invalid checkpoint reconstruction time: %d", it);
  while(ic >= 0 && it < sim->cpit[ic]*sim->dr) ic--;
  checkpoint_transfer(sim, 1, ic);
  offset = sim->cpit[ic];
  if(it == offset*sim->dr) return 0;

  l = it/sim->dr-offset+1;
  c = sim->nc-ic;
  if(l > 2 && c > 1){
    cp_binomial_redistribute(sim->cpit+ic, l, c);
    for(i = 0; i<c; i++) sim->cpit[ic+i] += offset;
  }
  i = 1;
  /* A schedule may assign several slots to the restored state. */
  while(ic+i < sim->nc && sim->cpit[ic+i] == offset)
    checkpoint_transfer(sim, 0, ic+i++);
  for(itt = offset*sim->dr; itt < it; itt++){
    timestepping_prediction(sim, itt, 0);
    timestepping_resolution(sim, itt, 0);
    add_source(acq, sim, itt);
    apply_abc(sim, 0);
    timestepping_correction(sim, itt, 0);
    while(ic+i < sim->nc && itt+1 == sim->cpit[ic+i]*sim->dr)
      checkpoint_transfer(sim, 0, ic+i++);
    steps++;
  }
  return steps;
}
