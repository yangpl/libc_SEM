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

    p[0]=0;
    if(c>=2){//more than 1 checkpoints including cpit[ic]
	//given l and c, determine r: beta(c,r-1)< l <= beta(c,r) 
	r=0;
	beta0=1;
	while(beta0<l){
	    r=r+1; 
	    beta0=beta0*(r+c)/r;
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
/*< get how many levels it performs in checkpointing scheme >*/
{
    int cpsteps,r,beta;

    if (nc < 1 || nc > nt) err("input errror: 1<=nc<=nt"); 

    r = 0;
    beta = 1;
    while (beta < nt) {
	r+=1;
	beta*=(r + nc)/r;
    }
    cpsteps=r*nt-beta*r/(nc+1);
    *levels=r;

    return cpsteps;
}

//=========================================================================
wave_type *wcp;//wavefields as checkpoints
void checkpoint_init()
/*< allocate and initialize memory units for checkpoints >*/
{
    int ic;

    wcp=alloc1(nc, sizeof(wave_type));
    for(ic=0; ic<nc; ic++){
	wcp[ic].uz=alloc2float(ng1, ng2);
	wcp[ic].ux=alloc2float(ng1, ng2);
	wcp[ic].vz=alloc2float(ng1, ng2);
	wcp[ic].vx=alloc2float(ng1, ng2);
    }
}

void checkpoint_close()
/*< free memory units for checkpoints >*/
{
    int ic;

    for(ic=0; ic<nc; ic++){
	free2float(wcp[ic].uz);
	free2float(wcp[ic].ux);
	free2float(wcp[ic].vz);
	free2float(wcp[ic].vx);
    }
    free1(wcp);
}

void checkpoint_transfer(bool c2w, wave_type *wfwd, int ic)
/*< transfer checkpoint to wavefield or vice verse >*/
{
    if(c2w){//checkpoint to wavefield
	memcpy(wfwd->uz[0],wcp[ic].uz[0],ng1*ng2*sizeof(float));
	memcpy(wfwd->ux[0],wcp[ic].ux[0],ng1*ng2*sizeof(float));
	memcpy(wfwd->vz[0],wcp[ic].vz[0],ng1*ng2*sizeof(float));
	memcpy(wfwd->vx[0],wcp[ic].vx[0],ng1*ng2*sizeof(float));
    }else{//wavefield to checkpoint
	memcpy(wcp[ic].uz[0],wfwd->uz[0],ng1*ng2*sizeof(float));
	memcpy(wcp[ic].ux[0],wfwd->ux[0],ng1*ng2*sizeof(float));
	memcpy(wcp[ic].vz[0],wfwd->vz[0],ng1*ng2*sizeof(float));
	memcpy(wcp[ic].vx[0],wfwd->vx[0],ng1*ng2*sizeof(float));
    }
}

/*
//demo for standard optimal/binomial checkpointing strategy
#include <mpi.h>
#include "cstd.h"
#include "sem2d.h"

void do_rtm()
{
    int it,ic,itt,l,c,shift,i,steps,i1,i2;
    float **image;

    FILE *fp;
    float vp0=3000.;// P-wave velocity
    float vs0=vp0/sqrt(3);// S-wave velocity
    float rho0=1000.;// density

    cpit=alloc1int(nc);
    wfwd=alloc1(1,sizeof(wave_type));
    wadj=alloc1(1,sizeof(wave_type));
    dobs=alloc1(1,sizeof(data_type));
    dcal=alloc1(1,sizeof(data_type));
    dres=alloc1(1,sizeof(data_type));
    if(idat_vz==1) {
	dobs->dvz=alloc2float(nt, acqui->nrec);
	dcal->dvz=alloc2float(nt, acqui->nrec);
	dres->dvz=alloc2float(nt, acqui->nrec);
	memset(dobs->dvz[0],0,nt*acqui->nrec*sizeof(float));
	memset(dcal->dvz[0],0,nt*acqui->nrec*sizeof(float));
	memset(dres->dvz[0],0,nt*acqui->nrec*sizeof(float));
    }
    if(idat_vx==1) {
	dobs->dvx=alloc2float(nt, acqui->nrec);
	dcal->dvx=alloc2float(nt, acqui->nrec);
	dres->dvx=alloc2float(nt, acqui->nrec);
	memset(dobs->dvx[0],0,nt*acqui->nrec*sizeof(float));
	memset(dcal->dvx[0],0,nt*acqui->nrec*sizeof(float));
	memset(dres->dvx[0],0,nt*acqui->nrec*sizeof(float));
    }
    read_data(dobs);//read observed data
    set_data_weight();

    auxilary_variables_init();
    timestepping_init(wfwd);
    timestepping_init(wadj);
    for(i2=0; i2<ng2; i2++){
        for(i1=0; i1<ng1; i1++){
            rho[i2][i1]=rho0;
            vp[i2][i1]=vp0;
            vs[i2][i1]=vs0;
	    if(i1==ng1/2) vp[i2][i1]=1.1*vp0;
            c11[i2][i1]=c33[i2][i1]=rho0*vp0*vp0;
            c13[i2][i1]=rho0*(vp0*vp0-2.*vs0*vs0);
            c55[i2][i1]=rho0*vs0*vs0;
        }
    }

    image=alloc2float(ng1,ng2);
    memset(image[0],0,ng1*ng2*sizeof(float));

    check_cfl(vp0, cflmax, dt);
    mass_matrix_init();//mass matrix built based on medium properties
    mass_matrix_abc(rho,vp,vs);
    mass_matrix_inverse();

    checkpoint_init();

    steps=nt/dr;
    if(steps*dr!=nt) err("nt is not multiple of decimation ratio dr!");
    cp_binomial_redistribute(cpit,steps,nc);

    //cp_binomial_redistribute(cpit,nt,nc);
    steps=0; ic=0;
    for(it=0; it<nt; it++){
        if(iproc==0 && it%50==0) printf("it-----%d\n", it);

	timestepping_forward1(dt,wfwd->uz,wfwd->ux,wfwd->vz,wfwd->vx,wfwd->az,wfwd->ax);
	add_source(wfwd->uz,wfwd->ux,it,dt);
	apply_abc(freesurf,wfwd->az,wfwd->ax,wfwd->vz,wfwd->vx,wi,rho,vp,vs,xi_x,xi_z,eta_x,eta_z,Je,ne1,ne2,N);
	timestepping_forward2(dt,wfwd->uz,wfwd->ux,wfwd->vz,wfwd->vx,wfwd->az,wfwd->ax);

	if(it==cpit[ic]) {//it is a checkpoint, store wavefield
	    //printf("cp[%d]=%d\n",ic,it);
	    checkpoint_transfer(false,wfwd,ic); //c2w=false
	    ic++;//update counter ic
	}
	steps++;
    }

    rtm_adjoint_source();
    for(it=nt-2; it>=0; it--){
        if(iproc==0 && it%50==0) printf("it-----%d\n", it);

	//1. adjoint simulation
	timestepping_forward1(dt,wadj->uz,wadj->ux,wadj->vz,wadj->vx,wadj->az,wadj->ax);
	add_adjoint_source(acqui,wadj->az,wadj->ax,it);
	apply_abc(freesurf,wadj->az,wadj->ax,wadj->vz,wadj->vx,wi,rho,vp,vs,xi_x,xi_z,eta_x,eta_z,Je,ne1,ne2,N);
	timestepping_forward2(dt,wadj->uz,wadj->ux,wadj->vz,wadj->vx,wadj->az,wadj->ax);

	//2. reconstruct forward wavefield using binomial checkpointing
	//first, find the closest checkpoint prior to current time step it
	ic=nc-1;
	while(ic>=0 && it<cpit[ic]) ic--;//then it>=cpit[ic]
	checkpoint_transfer(true,wfwd,ic);//c2w=true
	if(it>cpit[ic]){//step it is not checkpoint
	    //redistribute idle checkpoint between cpit[ic] and it
	    l=it-cpit[ic]+1;
	    c=nc-ic;
	    if(l>2 && c>1){
		shift=cpit[ic];
		cp_binomial_redistribute(cpit+ic,l,c);
		for(i=0; i<c; i++) cpit[i+ic]+=shift; //printf("cp[%d]=%d\n",i+ic,cpit[i+ic]);
	    }
	    i=1;
	    for(itt=cpit[ic]+1; itt<=it; itt++){
		//forward modeling
		timestepping_forward1(dt,wfwd->uz,wfwd->ux,wfwd->vz,wfwd->vx,wfwd->az,wfwd->ax);
		add_source(wfwd->uz,wfwd->ux,itt,dt);
		apply_abc(freesurf,wfwd->az,wfwd->ax,wfwd->vz,wfwd->vx,wi,rho,vp,vs,xi_x,xi_z,eta_x,eta_z,Je,ne1,ne2,N);
		timestepping_forward2(dt,wfwd->uz,wfwd->ux,wfwd->vz,wfwd->vx,wfwd->az,wfwd->ax);

		//store (nc-ic) snapshots into the idle checkpoints on the fly, may be used later
		while(ic+i<nc &&itt==cpit[ic+i]){//store wavefield into checkpoint
		    checkpoint_transfer(false,wfwd,ic+i);//c2w=false
		    i++;
		}
		steps++;
	    }
	}//forward wavefield at step it is available now

	//3. cross-correlation between forward field and adjoint field
	for(i2=0; i2<ng2; i2++){
	    for(i1=0; i1<ng1; i1++){
		image[i2][i1]+=wfwd->vx[i2][i1]*wadj->vx[i2][i1] +wfwd->vz[i2][i1]*wadj->vz[i2][i1];
	    }	
	}
    }
    checkpoint_close();
    printf("steps to recompute incident field=%d\n",steps);

    if(iproc==0){
	fp=fopen("image.bin","wb");
	fwrite(image[0],ng1*ng2*sizeof(float),1,fp);
	fclose(fp);
    }

    free1int(cpit);
    free2float(image);
    auxilary_variables_close();
    timestepping_close(wfwd);
    timestepping_close(wadj);
    free1(wfwd);
    free1(wadj);
    if(idat_vz==1) {
	free2float(dobs->dvz);
	free2float(dcal->dvz);
	free2float(dres->dvz);
    }
    if(idat_vx==1) {
	free2float(dobs->dvx);
	free2float(dcal->dvx);
	free2float(dres->dvx);
    }
    free1(dobs);
    free1(dcal);
    free1(dres);
}
*/
