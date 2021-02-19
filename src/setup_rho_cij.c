/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"

void setup_rho_cij(pbdir_t *pbdir)
/*< set up rho + cij in SEM modeling engine with physics check >*/
{
  int i1,i2;

  for(i2 = 0; i2<pbdir->ng2; i2++){
    for(i1 = 0; i1<pbdir->ng1; i1++){
      //check physics consistency according to given vp and vs
      if(pbdir->vp[i2][i1]<pbdir->vs[i2][i1]) // err("code stopped because vp<vs is detected!");
	pbdir->vp[i2][i1] = pbdir->vs[i2][i1];
      //check elastic matrix C is positive definite
      if(pbdir->vs[i2][i1] <= 0) err("code stopped because vs <= 0 is detected");

      pbdir->c11[i2][i1] = pbdir->c33[i2][i1] = pbdir->rho[i2][i1]*pbdir->vp[i2][i1]*pbdir->vp[i2][i1];
      pbdir->c13[i2][i1] = pbdir->rho[i2][i1]*(pbdir->vp[i2][i1]*pbdir->vp[i2][i1]-2.*pbdir->vs[i2][i1]*pbdir->vs[i2][i1]);
      pbdir->c55[i2][i1] = pbdir->rho[i2][i1]*pbdir->vs[i2][i1]*pbdir->vs[i2][i1];

      if(pbdir->c11[i2][i1]*pbdir->c33[i2][i1] <= pbdir->c13[i2][i1]*pbdir->c13[i2][i1]) 
	err("code stopped because c11*c33 <= c13^2 is detected");
    }
  }
}

