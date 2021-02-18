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

  if(l<0 || c<0) err("error input parameters: l or c"); 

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
    beta *= (r + nc)/r;
  }
  cpsteps = r*nt-beta*r/(nc+1);
  *levels = r;

  return cpsteps;
}


void checkpoint_init(pbdir_t *pbdir)
/*< allocate and initialize memory units for checkpoints >*/
{
  pbdir->cp_uz = alloc3float(pbdir->ng1, pbdir->ng2, pbdir->nc);
  pbdir->cp_ux = alloc3float(pbdir->ng1, pbdir->ng2, pbdir->nc);
  pbdir->cp_vz = alloc3float(pbdir->ng1, pbdir->ng2, pbdir->nc);
  pbdir->cp_vz = alloc3float(pbdir->ng1, pbdir->ng2, pbdir->nc);
}

void checkpoint_close(pbdir_t *pbdir)
/*< free memory units for checkpoints >*/
{
  free3float(pbdir->cp_uz);
  free3float(pbdir->cp_ux);
  free3float(pbdir->cp_vz);
  free3float(pbdir->cp_vx);
}

void checkpoint_transfer(pbdir_t *pbdir, int c2w, int ic)
/*< transfer checkpoint to wavefield or vice verse >*/
{
  if(c2w){//checkpoint to wavefield
    memcpy(pbdir->fwd_uz[0], pbdir->cp_uz[ic][0], pbdir->ng1*pbdir->ng2*sizeof(float));
    memcpy(pbdir->fwd_ux[0], pbdir->cp_ux[ic][0], pbdir->ng1*pbdir->ng2*sizeof(float));
    memcpy(pbdir->fwd_vz[0], pbdir->cp_vz[ic][0], pbdir->ng1*pbdir->ng2*sizeof(float));
    memcpy(pbdir->fwd_vx[0], pbdir->cp_vx[ic][0], pbdir->ng1*pbdir->ng2*sizeof(float));
  }else{//wavefield to checkpoint	    	       
    memcpy(pbdir->cp_uz[0], pbdir->fwd_uz[0], pbdir->ng1*pbdir->ng2*sizeof(float));
    memcpy(pbdir->cp_ux[0], pbdir->fwd_ux[0], pbdir->ng1*pbdir->ng2*sizeof(float));
    memcpy(pbdir->cp_vz[0], pbdir->fwd_vz[0], pbdir->ng1*pbdir->ng2*sizeof(float));
    memcpy(pbdir->cp_vx[0], pbdir->fwd_vx[0], pbdir->ng1*pbdir->ng2*sizeof(float));
  }

}
