/* set data weights mimicking sumute in Seismic Unix */
/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"
#include "mpi_info.h"

void setup_data_weight(acq_t *acq, sim_t *sim)
/*< set up data weighting used in RTM and FWI >*/
{
  static float PI = 3.14159265;
  int muteopt;
  int ntaper;//number of points for cosine taper
  int nxwdat;//number of points in x-axis for data weights
  float dxwdat;//spatial interval in x-axis for data weights
  int nxmute1,ntmute1,nxmute2,ntmute2,nxtmute;
  float *xwdat,*xmute1,*tmute1,*xmute2,*tmute2;

  int it,is,ir,id,k,itmute,itstart,itend,ntaper_true;
  float d1,d2,dist,s,tmute;

  //data weighting parameters
  if(!getparfloat("dxwdat",&dxwdat)) err("must give dxwdat =  ");
  if(!(nxwdat = countparval("xwdat"))) err("must give xwdat =  vector");
  xwdat = alloc1float(nxwdat); getparfloat("xwdat",xwdat);

  if(dxwdat <= 0) err("dxwdat must be positive");
  acq->xweight = alloc1float(acq->nrec);
  acq->wdat = alloc2float(sim->nt,acq->nrec);
  is = 0;
  for(ir = 0; ir<acq->nrec; ir++){
    //compute distance between source and receiver
    d1 = acq->s1[is]-acq->r1[ir];
    d2 = acq->s2[is]-acq->r2[ir];
    //d3 = acq->s3[is]-acq->r3[ir];
    dist = sqrt(d1*d1+d2*d2);//offset
    s = dist/dxwdat;
    id = (int)s;
    s = s-id;//reduced coordinate between 0 and 1
    //linear interpolation +extrapolation of the last value if the table is not big enough
    acq->xweight[ir] = xwdat[MIN(id,nxwdat-1)]*(1.-s) + xwdat[MIN(id+1,nxwdat-1)]*s;
    for(it = 0; it<sim->nt; it++) acq->wdat[ir][it] = acq->xweight[ir];
  }

  free1float(xwdat);

  //data muting parameters
  if(!getparint("ntaper",&ntaper)) ntaper = 0;
  if(!getparint("muteopt",&muteopt)) muteopt = 0;
  //0, do not mute; 1,mute above; 2, mute below; 3, mute above and below
  if(muteopt == 1||muteopt == 3){
    if (!(nxmute1 = countparval("xmute1"))) err("must give xmute1 =  vector");
    if (!(ntmute1 = countparval("tmute1"))) err("must give tmute1 =  vector");
    if (nxmute1  !=  ntmute1) err("length of xmute1, tmute1 must be the same");
    nxtmute = nxmute1;
    xmute1 = alloc1float(nxtmute);
    tmute1 = alloc1float(nxtmute);
    getparfloat("xmute1",xmute1);
    getparfloat("tmute1",tmute1);
    for(ir = 0; ir<acq->nrec; ir++){
      d1 = acq->s1[is]-acq->r1[ir];
      d2 = acq->s2[is]-acq->r2[ir];
      //d3 = acq->s3[is]-acq->r3[ir];
      dist = sqrt(d1*d1+d2*d2);//offset
      id = nxtmute-1;
      for(k = 0; k<nxtmute; k++){
	if(dist<xmute1[k]) { 
	  id = k-1; break; 
	}
      }
      if(id < 0){
        tmute = tmute1[0];
      }else if(id == nxtmute-1){
	tmute = tmute1[nxtmute-1];
      }else{
	s = (dist-xmute1[id])/(xmute1[id+1]-xmute1[id]);
	tmute = tmute1[id]*(1.-s)+tmute1[id+1]*s;//mute time
      }

      itmute = MIN(MAX(0,NINT(tmute/sim->dt)),sim->nt-1);//index of mute time
      itstart = MAX(0,itmute-ntaper);
      if(itmute == sim->nt-1) itstart = sim->nt-1;
      ntaper_true = itmute-itstart;//true ntaper
      for(it = 0; it<itstart; it++) acq->wdat[ir][it] = 0.;//apply front mute
      k = ntaper_true;
      for(it = itstart; it <= itmute; it++){
	s = ntaper_true > 0 ? 0.5*(1.+cos(k*PI/ntaper_true)) : 1.;
	acq->wdat[ir][it] *= s;//apply the taper
	k--;
      }
    }
    free1float(xmute1);
    free1float(tmute1);
  }
  if(muteopt == 2||muteopt == 3){
    if (!(nxmute2 = countparval("xmute2"))) err("must give xmute2 =  vector");
    if (!(ntmute2 = countparval("tmute2"))) err("must give tmute2 =  vector");
    if (nxmute2  !=  ntmute2) err("length of xmute2, tmute2 must be the same");
    nxtmute = nxmute2;
    xmute2 = alloc1float(nxtmute);
    tmute2 = alloc1float(nxtmute);
    getparfloat("xmute2",xmute2);
    getparfloat("tmute2",tmute2);
    for(ir = 0; ir<acq->nrec; ir++){
      d1 = acq->s1[is]-acq->r1[ir];
      d2 = acq->s2[is]-acq->r2[ir];
      //d3 = acq->s3[is]-acq->r3[ir];
      dist = sqrt(d1*d1+d2*d2);//offset
      id = nxtmute-1;
      for(k = 0; k<nxtmute; k++){
	if(dist<xmute2[k]) { 
	  id = k-1; break; 
	}
      }
      if(id < 0){
        tmute = tmute2[0];
      }else if(id == nxtmute-1){
	tmute = tmute2[nxtmute-1];
      }else{
	s = (dist-xmute2[id])/(xmute2[id+1]-xmute2[id]);
	tmute = tmute2[id]*(1.-s)+tmute2[id+1]*s;//mute time
      }

      itmute = MIN(MAX(0,NINT(tmute/sim->dt)),sim->nt-1);//index of mute time
      itend = MIN(sim->nt-1,itmute+ntaper);
      ntaper_true = itend-itmute;//true ntaper
      k = 1;
      for(it = itmute; it<itend; it++){
	s = ntaper_true > 0 ? 0.5*(1.+cos(k*PI/ntaper_true)) : 1.;
	acq->wdat[ir][it] *= s;//apply the taper
	k++;
      }
      for(it = itend; it<sim->nt; it++) acq->wdat[ir][it] = 0.;//tail mute
    }
    free1float(xmute2);
    free1float(tmute2);
  }

  if(iproc == 0){
    FILE *fp = fopen("data_weights.bin","wb");
    fwrite(acq->wdat[0],sim->nt*acq->nrec*sizeof(float),1,fp);
    fclose(fp);
  }

  /* 
  //two ways to obtain mute parameters: input file or parameter list
  char *xfile,*tfile;
  if (!(getparstring("xfile",&xfile) && getparstring("tfile",&tfile))) {
  if (!(nxmute = countparval("xmute"))) err("must give xmute =  vector");
  if (!(ntmute = countparval("tmute"))) err("must give tmute =  vector");
  if (nxmute  !=  ntmute) err("lengths of xmute, tmute must be the same");
  nxtmute = nxmute;
  xmute = alloc1float(nxtmute); getparfloat("xmute",xmute);
  tmute = alloc1float(nxtmute); getparfloat("tmute",tmute);
  } else {
  if(!getparint("nxtmute",&nxtmute)) err("length of xmute and tmute must be given!");
  xmute = alloc1float(nxtmute);
  tmute = alloc1float(nxtmute);

  if((fp = fopen(xfile,"r")) == NULL) err("cannot open xfile = %s",xfile);
  if (fread(xmute,sizeof(float),nxtmute,fp) != nxtmute) err("error reading xfile = %s",xfile);
  fclose(fp);

  if((fp = fopen(tfile,"r")) == NULL) err("cannot open tfile = %s",tfile);
  if (fread(tmute,sizeof(float),nxtmute,fp) != nxtmute) err("error reading tfile = %s\n",tfile);
  fclose(fp);
  }
  */
}

