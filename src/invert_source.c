/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include <mpi.h>
#include "cstd.h"
//put '#include <complex.h>' before '#include <fftw3.h>' to do direct arithmetic operations
#include <fftw3.h>
#include "sem2d.h"

void invert_source()
/*< invert source time function in FWI >*/
{
    FILE *fp;
    int it,irec,ntpow2,i;
    float maxval,eps,vpmax;
    float *num_real,*num_imag, *num_sum_real,*num_sum_imag,*den_sum,*den;
    fftw_complex *tmp,*num,*ddcal,*ddobs;
    fftw_plan fft,ifft;
    char number[5]; 
    char *fname, *newfname;

    if(!getparint("isrcpershot", &isrcpershot)) isrcpershot=0;
    //=1,estimate one source per shot; =0, estimate one source for all shots

    //-----------------------------------------------------------------------
    //1. simulate synthetic data (the Green's function) using Dirac delta source
    //-----------------------------------------------------------------------
    memset(wlt, 0, nt*sizeof(float)); wlt[0]=1;

    timestepping_init(wfwd);
    setup_rho_cij(rho,vp,vs);
    vpmax=examine_dt_dx();
    computing_box_init(vpmax, false);
    mass_matrix_init();//mass matrix built based on medium properties
    mass_matrix_abc(rho,vp,vs);
    mass_matrix_inverse();
    for(it=0; it<nt; it++){
        if(iproc==0 && it%50==0) printf("it-----%d\n", it);

	timestepping_prediction(wfwd->uz,wfwd->ux,wfwd->vz,wfwd->vx,it,false);
	timestepping_resolution(wfwd->uz,wfwd->ux,wfwd->az,wfwd->ax,it,false);
	add_source(wfwd->uz,wfwd->ux,it);
	apply_abc(wfwd->az,wfwd->ax,wfwd->vz,wfwd->vx,rho,vp,vs);
	timestepping_correction(wfwd->uz,wfwd->ux,wfwd->vz,wfwd->vx,wfwd->az,wfwd->ax,it,false);

	extract_wavefield(wfwd,dcal,it);
    }
    computing_box_close(false);
    timestepping_close(wfwd);

    //----------------------------------------------------------------------
    //2. Source estimated by Green's function in frequency domain
    //see Pratt 1999 Geophysics, eqn 17
    //----------------------------------------------------------------------
    ntpow2=1;
    while(ntpow2<nt) { ntpow2*=2; } // then ntpow2 is the 2^power, >=nt

    den=alloc1float(ntpow2);
    num=(fftw_complex*)fftw_malloc(sizeof(fftw_complex)*ntpow2);
    ddcal=(fftw_complex*)fftw_malloc(sizeof(fftw_complex)*ntpow2);
    ddobs=(fftw_complex*)fftw_malloc(sizeof(fftw_complex)*ntpow2);
    tmp=(fftw_complex*)fftw_malloc(sizeof(fftw_complex)*ntpow2);
    fft=fftw_plan_dft_1d(ntpow2, tmp, tmp, FFTW_FORWARD, FFTW_ESTIMATE);
    ifft=fftw_plan_dft_1d(ntpow2, tmp, tmp, FFTW_BACKWARD, FFTW_ESTIMATE);

    for(it=0; it<ntpow2; it++){
	num[it]=0;
	den[it]=0;
    }
    if(idat_vz==1){
	for(irec=0; irec<acqui->nrec; irec++){
	    for(it=0; it<nt; it++) tmp[it]=dcal->dvz[irec][it]*acqui->xweight[irec];
	    for(it=nt; it<ntpow2; it++) tmp[it]=0;
	    fftw_execute(fft);
	    memcpy(ddcal,tmp,ntpow2*sizeof(complex));

	    for(it=0; it<nt; it++) tmp[it]=dobs->dvz[irec][it]*acqui->xweight[irec];
	    for(it=nt; it<ntpow2; it++) tmp[it]=0;
	    fftw_execute(fft);
	    memcpy(ddobs,tmp,ntpow2*sizeof(complex));

	    //compute the numerator and denominator of eqn 17
	    for(it=0; it<ntpow2; it++){
		num[it]+=conj(ddcal[it])*ddobs[it];
		den[it]+=creal(conj(ddcal[it])*ddcal[it]);
	    }
	}
    }
    if(idat_vx==1){
	for(irec=0; irec<acqui->nrec; irec++){
	    for(it=0; it<nt; it++) tmp[it]=dcal->dvx[irec][it]*acqui->xweight[irec];
	    for(it=nt; it<ntpow2; it++) tmp[it]=0;
	    fftw_execute(fft);
	    memcpy(ddcal,tmp,ntpow2*sizeof(complex));

	    for(it=0; it<nt; it++) tmp[it]=dobs->dvx[irec][it]*acqui->xweight[irec];
	    for(it=nt; it<ntpow2; it++) tmp[it]=0;
	    fftw_execute(fft);
	    memcpy(ddobs,tmp,ntpow2*sizeof(complex));

	    //compute the numerator and denominator of eqn 17
	    for(it=0; it<ntpow2; it++){
		num[it]+=conj(ddcal[it])*ddobs[it];
		den[it]+=creal(conj(ddcal[it])*ddcal[it]);
	    }
	}
    }

    if(isrcpershot==0){
	num_real=alloc1float(ntpow2);
	num_imag=alloc1float(ntpow2);
	num_sum_real=alloc1float(ntpow2);
	num_sum_imag=alloc1float(ntpow2);
	den_sum=alloc1float(ntpow2);
	for(i=0; i<ntpow2; i++) {
	    num_real[i]=creal(num[i]);
	    num_imag[i]=cimag(num[i]);
	}
	MPI_Allreduce(num_real,num_sum_real,ntpow2,MPI_FLOAT,MPI_SUM,MPI_COMM_WORLD);
	MPI_Allreduce(num_imag,num_sum_imag,ntpow2,MPI_FLOAT,MPI_SUM,MPI_COMM_WORLD);
	MPI_Allreduce(den,     den_sum,     ntpow2,MPI_FLOAT,MPI_SUM,MPI_COMM_WORLD);
	for(i=0; i<ntpow2; i++) {
	    num[i]=num_sum_real[i]+I*num_sum_imag[i];
	    den[i]=den_sum[i];
	}

	free1float(num_real);
	free1float(num_imag);
	free1float(num_sum_real);
	free1float(num_sum_imag);
	free1float(den_sum);
    }
    MPI_Barrier(MPI_COMM_WORLD);

    //num[] and den[] sums over all traces, then do the division
    maxval=fabs(den[0]);
    for(it=0; it<ntpow2; it++){ 
	if(maxval<fabs(den[it])) maxval=fabs(den[it]);
    }
    eps=1.e-5*maxval;
    for(it=0; it<ntpow2; it++) tmp[it]=num[it]/(den[it]+eps);
    //Inverse Fourier transform back to time domain
    fftw_execute(ifft);//keep in mind there is missing factor 1/N after this step
    //truncate real part of src to be of length nt
    for(it=0; it<nt; it++) wlt[it]=creal(tmp[it])/ntpow2;

    fname="src_inverted.bin";
    if(isrcpershot==1){
	sprintf(number, "%04d", iproc);
	newfname=malloc(strlen(fname)+strlen(number)+1);
	strcpy(newfname, fname);
	strcat(newfname, number);

	fp=fopen(newfname,"wb");
	fwrite(wlt, nt*sizeof(float), 1, fp);
	fclose(fp);

	free(newfname);
    }else{
	if(iproc==0){
            fp=fopen(fname,"wb");
            fwrite(wlt, nt*sizeof(float), 1, fp);
            fclose(fp);
	}
    }

    fftw_destroy_plan(fft);
    fftw_destroy_plan(ifft);
    fftw_free(tmp);
    free1complex(num);
    free1float(den);
    free1complex(ddcal);
    free1complex(ddobs);

}
