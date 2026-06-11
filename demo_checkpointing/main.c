/* Optimal checkpointing  in C

   Copyright (c) Pengliang Yang, 2017, Univ. Grenoble Alpes
   Homepage: https://yangpl.wordpress.com
   E-mail: ypl.2100@gmail.com  

   Validation note:
   This binomial checkpointing demo was checked against the downloaded REVOLVE
   offline implementation for the useful range 1 <= nc < nt. The checks compared
   cp_steps(nt,nc) with REVOLVE::numforw(nt,nc), the simulated forward-step count
   in this driver with REVOLVE's prediction, and the initial checkpoint locations
   from cp_binomial_redistribute() with REVOLVE's initial takeshot locations.
   Tested cases included all nt=2..200 with nc=1..min(nt-1,20), plus selected
   larger cases such as (nt,nc)=(256,8), (511,9), (1000,10), (1001,10),
   (2048,11), and (4096,12); all matched.

   Caveat:
   When nc == nt, the forward-step formula/count still matches REVOLVE, but
   cp_binomial_redistribute() may fill the redundant final checkpoint slot with
   a duplicate useful checkpoint, while REVOLVE simply leaves that slot unused.
   Treat the meaningful operating range as nc < nt.
*/
#include <stdlib.h>
#include <stdio.h>
#include <math.h>

#define NINT(x) ((int)((x)>0.0?(x)+0.5:(x)-0.5))

void cp_binomial_redistribute(int *p, int l, int c)
/*< checkpointing positioning based on reference [3] >*/
{
  int r,i,j,beta0,beta1,beta2,beta3,beta4,beta5,ds;

  if(l<0 || c<0) { printf("Error in input parameters: l or c\n"); return;}

  p[0] = 0;
  if(c>=2){//more than 1 checkpoints including cp[ic]
    //given l and c, determine r: beta(c,r-1)< l <= beta(c,r) 
    r = 0;
    beta0 = 1;
    while(beta0<l){
      r = r+1; 
      beta0 = beta0*(r+c)/r;
    }
    for(i=0; i<c-1; i++){
      //beta0=beta(c-i,r)
      beta0=1; ds=c-i;
      for(j=1; j<=r; j++) beta0=beta0*(ds+j)/j;

      //beta1=beta(c-i,r-1)
      beta1=beta0*r/(ds+r);

      //beta5=beta(c-i-1,r-1)
      beta5=1;
      if(ds>1) {beta5=beta1*ds/(ds+r-1);}

      //beta2=beta(c-i-2,r-1)
      if(ds==1) {
	beta2=0;
      }else if (ds>2) {
	beta2=beta5*(ds-1)/(ds+r-2);
      }else{
	beta2=1;
      }

      //beta3=beta(c-i,r-2)
      beta3=beta5*(r-1)/ds;

      //beta4=beta(c-i-3,r)
      if(ds<3) {
	beta4=0;
      } else if(ds>3){
	beta4=beta2*(ds-2)/r;
      }else{
	beta4=1;
      }

      if(l<=beta1+beta2+p[i]) {
	p[i+1]=p[i]+beta3;
      }else if (l>=beta0-beta4+p[i]) {
	p[i+1]=p[i]+beta1;
      } else{
	p[i+1]=l-beta5-beta2;
      }
    }
  }
}

int cp_steps(int nt,int nc,int *levels)
/*< get how many levels it performs in checkpointing scheme>*/
{
  int cpsteps,r,beta;

  if (nc < 1 || nc > nt) { printf("input errror: 1<=nc<=nt\n"); return -1; }

  r = 0;
  beta = 1;
  while (beta < nt) {
    r+=1;
    beta = beta*(r + nc)/r;
  }
  cpsteps=r*nt-beta*r/(nc+1);
  *levels=r;

  return cpsteps;
}

void state_store()
{

}

void state_restore()
{

}

void state_forward()
{

}

void adjoint_backward()
{

}


int main (int argc, char **argv)
{
  int steps; //REVOLVE-style forward and recomputed-forward steps
  int forward_steps; //forward/recomputed forward operator applications counted by this demo
  int reverse_steps; //adjoint operator applications
  int r; //how many levels we perform for optimal checkpointing
  int ia, it, jt, ic, jc, base;
  int l; //length of the current recomputation interval, including its base checkpoint
  int c; //number of checkpoint slots available from the base checkpoint onward

  int nt = 1000;//total number of steps in forward simulation
  int nc = 10;// NINT(log(nt)/log(2.));//NINT=nearest integer, number of checkpoints used

  for (ia = 1; ia < argc; ia++) {
    if (sscanf(argv[ia], "nt=%d", &nt) == 1) continue;
    if (sscanf(argv[ia], "nc=%d", &nc) == 1) continue;
    fprintf(stderr, "unknown argument: %s\n", argv[ia]);
    return 1;
  }

  steps = cp_steps(nt, nc, &r);//direct give predicted number of steps
  printf("nt=%d\n", nt);
  printf("optimal number of checkpoints nc=%d\n",nc);
  printf("it requires: %d time steps with %d levels of checkpointing\n", steps, r);

  int *cp = malloc(nc*sizeof(int)); //time step index of checkpoints
  cp_binomial_redistribute(cp, nt, nc);

  steps = 0;//count forward steps actually used, should be equal to cpsteps
  reverse_steps = 0;
  ic = 0;
  if(ic<nc && cp[ic]==0) {//initial wavefield checkpoint
    printf("checkpoint %d at %d\n",ic,0);
    state_store(); //store wavefield at checkpoint
    ic++;//update checkpoint counter ic
  }
  for(it=1; it<nt; it++){
    state_forward();//forward field, move one step forward
    steps++;//update counter
    
    if(ic<nc && it==cp[ic]) {//it is a checkpoint
      printf("checkpoint %d at %d\n", ic, it);
      state_store(); //store wavefield at checkpoint
      ic++;//update counter ic
    }
  }//end for it

  for(it=nt-2; it>=0; it--){
    adjoint_backward();//adjoint field, one step backwards 
    reverse_steps++;

    //search the closest checkpoint prior to step-it, do it backwards
    ic = nc-1;//start from last [index=nc-1] to the first [index=0]
    while(ic>=0 && it<cp[ic]) ic--;  //then it>=cp[ic]
    if(ic<0) {
      fprintf(stderr, "failed to find a checkpoint before time step %d\n",it);
      free(cp);
      return 1;
    }//end if

    if(it>cp[ic]){//redistribute idle checkpoint in [cp[ic], it]
      state_restore();// Restore the field from cp[ic] before recomputing when the adjoint step is beyond that checkpoint.
      l = it-cp[ic]+1;//length of the current recomputation interval, including its base checkpoint
      c = nc-ic;//number of checkpoint slots available from the base checkpoint onward
      if(l>2 && c>1){
	base = cp[ic];
	cp_binomial_redistribute(&cp[ic], l, c);
	for(jc=0; jc<c; jc++) cp[jc+ic] += base;
      }

      // Recompute forward from the base checkpoint to the current adjoint step.
      jc = ic+1;//checkpoint slot index used while storing recomputed fields
      for(jt=cp[ic]+1; jt<=it; jt++){
	state_forward();//forward field, move one step forward
	steps++;//update step counter
	
	if(jc<nc && jt==cp[jc]){
	  state_store(); //store wavefield at checkpoint
	  jc++;//update checkpoint index
	}
      }//end if jt

    }//end if it

  }//end for it

  forward_steps = steps;

  printf("actual forward steps used: %d\n", forward_steps);//should be the same as prediction
  printf("actual reverse steps in this demo convention: %d\n", reverse_steps);
  printf("actual total in this demo convention: %d\n", forward_steps + reverse_steps);
  free(cp);

  return 0;   
}
