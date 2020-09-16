/* main program for wave modeling, migration and inversion using SEM */
/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include <mpi.h>
#include "cstd.h"
#include "sem2d.h"

void do_modeling();
void do_rtm();
void do_fwi();

int main(int argc, char **argv)
{
    char *acquifile,*wltfile,*topofile,*vpfile,*vsfile,*rhofile;
    FILE *fp;

    MPI_Init(&argc,&argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &iproc);
    MPI_Comm_size(MPI_COMM_WORLD, &nproc);

    initargs(argc, argv);//initialize arguments
    acqui=alloc1(1, sizeof(acqui_type));

    if(!getparint("mode", &mode)) mode=0;
    if(iproc==0){
	printf("=====================================================\n");
	printf("           Welcome to 2D SEM code                    \n");
	printf("=====================================================\n");
	if(mode==0) printf(" Forward modeling \n");
	else if(mode==1) printf(" FWI for medium parameters \n");
	else if(mode==2) printf(" RTM in the time domain \n");
	else if(mode==3) printf(" FWI source inversion \n");
	else if(mode==4) printf(" Output FWI gradient \n");
	printf("=====================================================\n");
    }
    if(!getparstring("acquifile", &acquifile)) err("must give acquifile= ");
    if(!getparint("N", &N)) N=4;//N-th order of lagrange polynomial, N+1 points
    if(!getparint("ne1", &ne1)) ne1=60; //number of elements in 1st dimension
    if(!getparint("ne2", &ne2)) ne2=64; //number of elements in 2nd dimension
    ng1=ne1*N+1; //global number of degree of freedom
    ng2=ne2*N+1; //global number of degree of freedom
    ng12=ng1*ng2;
    if(!getparfloat("dt",&dt)) dt=0.001;//temporal sampling
    if(!getparint("nt", &nt)) nt=600;   //total number of time steps
    if(!getparfloat("cflmax",&cflmax)) cflmax=0.4; //maximum value for CFL condition
    if(!getparint("freesurf", &freesurf)) freesurf=1;//free surface on for modeling, FWI
    if(!getparint("idat_vz", &idat_vz)) idat_vz=1;//extract data vz
    if(!getparint("idat_vx", &idat_vx)) idat_vx=1;//extract data vx
    if(!getparint("isrc_vz", &isrc_vz)) isrc_vz=1;//inject point force vz 
    if(!getparint("isrc_vx", &isrc_vx)) isrc_vx=0;//inject point force vx
    if(!getparfloat("mzz", &mzz)) mzz=0;//moment tensor mzz
    if(!getparfloat("mxx", &mxx)) mxx=0;//moment tensor mxx
    if(!getparfloat("mzx", &mzx)) mzx=0;//moment tensor mzx
    if(!getparint("isrc_mzz", &isrc_mzz)) isrc_mzz=0;//1=inject, 0=not inject mzz
    if(!getparint("isrc_mxx", &isrc_mxx)) isrc_mxx=0;//1=inject, 0=not inject mxx
    if(!getparint("isrc_mzx", &isrc_mzx)) isrc_mzx=0;//1=inject, 0=not inject mzx
    if(!getparint("n1",&n1)) err("must give n1= for FD grid");
    if(!getparint("n2",&n2)) err("must give n2= for FD grid");
    n12=n1*n2;
    if(iproc==0) printf("nt=%d n1=%d n2=%d ng1=%d ng2=%d\n",nt,n1,n2,ng1,ng2);
    if(!getparfloat("d1",&d1)) err("must give d1= for FD grid"); 
    if(!getparfloat("d2",&d2)) err("must give d2= for FD grid");
    if(!getparfloat("freqmax", &freqmax)) err("must give freqmax= for wavelet");
    if(!getparfloat("zmin", &acqui->zmin)) acqui->zmin=0;
    if(!getparfloat("zmax", &acqui->zmax)) acqui->zmax=acqui->zmin+(n1-1)*d1;
    if(!getparfloat("xmin", &acqui->xmin)) acqui->xmin=0;
    if(!getparfloat("xmax", &acqui->xmax)) acqui->xmax=acqui->xmin+(n2-1)*d2;

    if(!getparstring("wltfile",&wltfile)) err("mute give wltfile= ");
    if(!(getparstring("vpfile",&vpfile))) err("must give vpfile= ");
    if(!(getparstring("vsfile",&vsfile))) err("must give vsfile= ");
    if(!(getparstring("rhofile",&rhofile))) err("must give rhofile= ");
    if(mode!=0) { //check input data is in SU or binary format
	if(!getparint("idat_su", &idat_su)) idat_su=0;
    }
    nc=0;//modeling, no need for checkpoints
    if(mode==1||mode==2||mode==4){
	if(!getparint("nc", &nc)) nc=NINT(log(nt)/log(2.));
	//number of checkpoints,default=optimal value
	if(!getparint("dr", &dr)) dr=8;//decimation ratio from CFL to Nyquist
	if(nt%dr!=0) err("nt must be a multiple of dr!");
    }

    fdvp=alloc2float(n1, n2);
    fdvs=alloc2float(n1, n2);
    fdrho=alloc2float(n1, n2);
    acqui->topo=alloc1float(ne2+1);
    xi=alloc1float(N+1); //GLL points
    wi=alloc1float(N+1); //GLL weights
    dlag=alloc2float(N+1, N+1); //derivatives of Lagrange polynomial
    map1=alloc2int(N+1, ne1);
    map2=alloc2int(N+1, ne2);
    wlt=alloc1float(nt); //source wavelet
    rho=alloc2float(ng1, ng2);
    vp=alloc2float(ng1, ng2);
    vs=alloc2float(ng1, ng2);
    c11=alloc2float(ng1, ng2);
    c13=alloc2float(ng1, ng2);
    c33=alloc2float(ng1, ng2);
    c55=alloc2float(ng1, ng2);
    Mz=alloc2float(ng1, ng2);
    Mx=alloc2float(ng1, ng2);
    Je=alloc4float(N+1, N+1, ne1, ne2);
    xi_z=alloc4float(N+1, N+1, ne1, ne2);
    xi_x=alloc4float(N+1, N+1, ne1, ne2);
    eta_z=alloc4float(N+1, N+1, ne1, ne2);
    eta_x=alloc4float(N+1, N+1, ne1, ne2);
    coord=alloc4float(2, 4, ne1, ne2);
    tmpz1=alloc2float(N+1, N+1);
    tmpx1=alloc2float(N+1, N+1);
    tmpz2=alloc2float(N+1, N+1);
    tmpx2=alloc2float(N+1, N+1);
    w1=alloc1float(N+1);
    w2=alloc1float(N+1);
    MPI_Barrier(MPI_COMM_WORLD);

    //GLL points, weights and the derivates of Lagrange polynomial
    gll_init(N, ne1, ne2, xi, wi, dlag, map1, map2);
    //if(!getparstring("topofile",&topofile)) err("must give topofile= ");
    if(mode==1||mode==2||mode==4){
	if(nc>0) cpit=alloc1int(nc);
	valence=alloc2float(ng1,ng2);
	mesh_valence_init();
    }

    fp=fopen(wltfile,"rb");
    if(fp==NULL) err("cannot open wltfile=%s",wltfile);
    if(fread(wlt,sizeof(float),nt,fp)!=nt) err("error reading vsfile=%s",wltfile);
    fclose(fp);
    fp=fopen(vpfile,"rb");
    if(fp==NULL) err("cannot open vpfile=%s",vpfile);
    if(fread(fdvp[0],sizeof(float),n12,fp)!=n12) err("error reading vpfile=%s",vpfile);
    fclose(fp);
    fp=fopen(vsfile,"rb");
    if(fp==NULL) err("cannot open vsfile=%s",vsfile);
    if(fread(fdvs[0],sizeof(float),n12,fp)!=n12) err("error reading vsfile=%s",vsfile);
    fclose(fp);
    fp=fopen(rhofile,"rb");
    if(fp==NULL) err("cannot open rhofile=%s",rhofile);
    if(fread(fdrho[0],sizeof(float),n12,fp)!=n12) err("error reading rhofile=%s \n",rhofile);
    fclose(fp);

/*
  fp=fopen(topofile,"r");
  if(fp==NULL){fprintf(stderr,"error opening file");exit(1);}
  int nline=0;//count the number of lines in the file
  while(!feof(fp)) { if(fgetc(fp)== '\n') nline++; }
  rewind(fp);

  ztopo=alloc1float(nlines);
  xtopo=alloc1float(nlines);
  for(int i=0; i<nlines; i++) fscanf(fp,"%f %f",&ztopo[i],&xtopo[i]);
  fclose(fp);

  //sort xtopo in ascending order, switch ztopo at the same time
  for(int i = 0; i < nlines; i++) {
  for (int j = i + 1; j < nlines; j++){
  if (xtopo[i] > xtopo[j]) {
  float a=xtopo[i];
  xtopo[i]=xtopo[j];
  xtopo[j]=a;
		
  a=ztopo[i];
  ztopo[i]=ztopo[j];
  ztopo[j]=a;
  }
  }
  }    
*/
    //2.5 x period in sinusoidal shape
    for(int ie2=0; ie2<=ne2; ie2++)	{
	//acqui->topo[ie2]=50*(1.+cos(2.*PI*4.*ie2/ne2));
	acqui->topo[ie2]=0.;
    }
    if(iproc==0){ 
	fp=fopen("topo.txt","w");
	for(int ie2=0; ie2<=ne2; ie2++) {
	    float x0=(acqui->xmax-acqui->xmin)*ie2/ne2;
	    float z0=acqui->topo[ie2];
	    fprintf(fp,"%f \t %f\n", z0, x0);
	}
        fclose(fp);
    }

    mesh_init(coord,acqui,ne1,ne2);
    if(idat_su==1) su_data_init(acquifile, acqui);
    else acqui_init(acquifile, acqui);

    mesh_proj(true,fdrho,rho,d1,d2,n1,n2);
    mesh_proj(true,fdvp,vp,d1,d2,n1,n2);
    mesh_proj(true,fdvs,vs,d1,d2,n1,n2);

    //====================do the job here========================
    if(mode==0) do_modeling(); //mode=0
    else if(mode==2) do_rtm(); //mode=2
    else do_fwi();//mode=1,3,4
    //===========================================================

    free2float(fdvp);
    free2float(fdvs);
    free2float(fdrho);
    free1float(acqui->topo);

    free1float(xi);
    free1float(wi);
    free2float(dlag);
    free2int(map1);
    free2int(map2);
    free1float(wlt);
    free2float(rho);
    free2float(vp);
    free2float(vs);
    free2float(c11);
    free2float(c13);
    free2float(c33);
    free2float(c55);
    free2float(Mz);
    free2float(Mx);
    free4float(Je);
    free4float(xi_z);
    free4float(xi_x);
    free4float(eta_z);
    free4float(eta_x);
    free4float(coord);
    free2float(tmpz1);
    free2float(tmpx1);
    free2float(tmpz2);
    free2float(tmpx2);
    free1float(w1);
    free1float(w2);
    if(mode==1||mode==2||mode==4) {
	if(nc>0) free1int(cpit);
	free2float(valence);
    }
    acqui_close(acqui);

    MPI_Finalize();
    return 0;
}
