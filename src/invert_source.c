/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include <mpi.h>
#include "cstd.h"
#include <fftw3.h>
#include "sem2d.h"
#include "mpi_info.h"

void mesh_init(acq_t *acq, sim_t *sim);
void mesh_valence_init(sim_t *sim);
void mesh_proj(acq_t *acq, sim_t *sim, int fd2sem, float **field_fd, float **field_sem);
void save_wavefield(sim_t *sim, char *filename, float **uz, float **ux);

void extract_wavefield(acq_t *acq, sim_t *sim, int it);

void read_data(acq_t *acq, sim_t *sim);
void write_data(acq_t *acq, sim_t *sim);

void setup_rho_cij(sim_t *sim);
void setup_data_weight(acq_t *acq, sim_t *sim);


void mass_matrix_init(sim_t *sim);
void mass_matrix_inverse();
void mass_matrix_abc(sim_t *sim);
void apply_abc(sim_t *sim, int adj);

void examine_dt_dx(sim_t *sim);

void computing_box_init(acq_t *acq, sim_t *sim, int adj);
void computing_box_close(sim_t *sim, int adj);

void timestepping_init(sim_t *sim, int adj);
void timestepping_close(sim_t *sim, int adj);
void timestepping_prediction(sim_t *sim, int it, int adj);
void timestepping_resolution(sim_t *sim, int it, int adj);
void timestepping_correction(sim_t *sim, int it, int adj);

void add_source(acq_t *acq, sim_t *sim, int it);

void invert_source(acq_t *acq, sim_t *sim)
/*< invert source time function in FWI >*/
{
  FILE *fp;
  int adj, it,irec,ntpow2,i;
  float maxval,eps;
  float *num_real,*num_imag, *num_sum_real,*num_sum_imag,*den_sum,*den;
  fftw_complex *tmp,*num,*ddcal,*ddobs;
  fftw_plan fft,ifft;
  char number[5]; 
  char *fname, *newfname;

  if(!getparint("isrcpershot", &sim->isrcpershot)) sim->isrcpershot = 0;
  // = 1,estimate one source per shot;  = 0, estimate one source for all shots

  if(sim->idat_vz == 1) {
    sim->dobs_vz = alloc2float(sim->nt, acq->nrec);
    sim->dcal_vz = alloc2float(sim->nt, acq->nrec);
    memset(sim->dobs_vz[0],0,sim->nt*acq->nrec*sizeof(float));
    memset(sim->dcal_vz[0],0,sim->nt*acq->nrec*sizeof(float));
  }
  if(sim->idat_vx == 1) {
    sim->dobs_vx = alloc2float(sim->nt, acq->nrec);
    sim->dcal_vx = alloc2float(sim->nt, acq->nrec);
    memset(sim->dobs_vx[0],0,sim->nt*acq->nrec*sizeof(float));
    memset(sim->dcal_vx[0],0,sim->nt*acq->nrec*sizeof(float));
  }
  read_data(acq, sim);//read observed data

  //-----------------------------------------------------------------------
  //1. simulate synthetic data (the Green's function) using Dirac delta source
  //-----------------------------------------------------------------------
  memset(sim->wlt, 0, sim->nt*sizeof(float)); sim->wlt[0] = 1;
  adj = 0;    
  timestepping_init(sim, adj);
  setup_rho_cij(sim);
  examine_dt_dx(sim);
  computing_box_init(acq, sim, adj);
  mass_matrix_init(sim);
  mass_matrix_abc(sim);
  mass_matrix_inverse(sim);
  for(it = 0; it<sim->nt; it++){
    if(iproc == 0 && it%50 == 0) printf("it-----%d\n", it);

    timestepping_prediction(sim, it, adj);
    timestepping_resolution(sim, it, adj);
    add_source(acq, sim, it);
    apply_abc(sim, adj);
    timestepping_correction(sim, it, adj);

    extract_wavefield(acq, sim, it);
  }
  computing_box_close(sim, adj);
  timestepping_close(sim, adj);

  //----------------------------------------------------------------------
  //2. Source estimated by Green's function in frequency domain
  //see Pratt 1999 Geophysics, eqn 17
  //----------------------------------------------------------------------
  ntpow2 = 1;
  while(ntpow2<sim->nt) { ntpow2 *= 2; } // then ntpow2 is the 2^power,  >= nt

  den = alloc1float(ntpow2);
  num = (fftw_complex*)fftw_malloc(sizeof(fftw_complex)*ntpow2);
  ddcal = (fftw_complex*)fftw_malloc(sizeof(fftw_complex)*ntpow2);
  ddobs = (fftw_complex*)fftw_malloc(sizeof(fftw_complex)*ntpow2);
  tmp = (fftw_complex*)fftw_malloc(sizeof(fftw_complex)*ntpow2);
  fft = fftw_plan_dft_1d(ntpow2, tmp, tmp, FFTW_FORWARD, FFTW_ESTIMATE);
  ifft = fftw_plan_dft_1d(ntpow2, tmp, tmp, FFTW_BACKWARD, FFTW_ESTIMATE);

  for(it = 0; it<ntpow2; it++){
    num[it] = 0;
    den[it] = 0;
  }
  if(sim->idat_vz == 1){
    for(irec = 0; irec<acq->nrec; irec++){
      for(it = 0; it<sim->nt; it++) tmp[it] = sim->dcal_vz[irec][it]*acq->xweight[irec];
      for(it = sim->nt; it<ntpow2; it++) tmp[it] = 0;
      fftw_execute(fft);
      memcpy(ddcal,tmp,ntpow2*sizeof(complex));

      for(it = 0; it<sim->nt; it++) tmp[it] = sim->dobs_vz[irec][it]*acq->xweight[irec];
      for(it = sim->nt; it<ntpow2; it++) tmp[it] = 0;
      fftw_execute(fft);
      memcpy(ddobs,tmp,ntpow2*sizeof(complex));

      //compute the numerator and denominator of eqn 17
      for(it = 0; it<ntpow2; it++){
	num[it] += conj(ddcal[it])*ddobs[it];
	den[it] += creal(conj(ddcal[it])*ddcal[it]);
      }
    }
  }
  if(sim->idat_vx == 1){
    for(irec = 0; irec<acq->nrec; irec++){
      for(it = 0; it<sim->nt; it++) tmp[it] = sim->dcal_vx[irec][it]*acq->xweight[irec];
      for(it = sim->nt; it<ntpow2; it++) tmp[it] = 0;
      fftw_execute(fft);
      memcpy(ddcal,tmp,ntpow2*sizeof(complex));

      for(it = 0; it<sim->nt; it++) tmp[it] = sim->dobs_vx[irec][it]*acq->xweight[irec];
      for(it = sim->nt; it<ntpow2; it++) tmp[it] = 0;
      fftw_execute(fft);
      memcpy(ddobs,tmp,ntpow2*sizeof(complex));

      //compute the numerator and denominator of eqn 17
      for(it = 0; it<ntpow2; it++){
	num[it] += conj(ddcal[it])*ddobs[it];
	den[it] += creal(conj(ddcal[it])*ddcal[it]);
      }
    }
  }

  if(sim->isrcpershot == 0){
    num_real = alloc1float(ntpow2);
    num_imag = alloc1float(ntpow2);
    num_sum_real = alloc1float(ntpow2);
    num_sum_imag = alloc1float(ntpow2);
    den_sum = alloc1float(ntpow2);
    for(i = 0; i<ntpow2; i++) {
      num_real[i] = creal(num[i]);
      num_imag[i] = cimag(num[i]);
    }
    MPI_Allreduce(num_real,num_sum_real,ntpow2,MPI_FLOAT,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(num_imag,num_sum_imag,ntpow2,MPI_FLOAT,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(den,     den_sum,     ntpow2,MPI_FLOAT,MPI_SUM,MPI_COMM_WORLD);
    for(i = 0; i<ntpow2; i++) {
      num[i] = num_sum_real[i]+I*num_sum_imag[i];
      den[i] = den_sum[i];
    }

    free1float(num_real);
    free1float(num_imag);
    free1float(num_sum_real);
    free1float(num_sum_imag);
    free1float(den_sum);
  }
  MPI_Barrier(MPI_COMM_WORLD);

  //num[] and den[] sums over all traces, then do the division
  maxval = fabs(den[0]);
  for(it = 0; it<ntpow2; it++){ 
    if(maxval<fabs(den[it])) maxval = fabs(den[it]);
  }
  eps = 1.e-5*maxval;
  for(it = 0; it<ntpow2; it++) tmp[it] = num[it]/(den[it]+eps);
  //Inverse Fourier transform back to time domain
  fftw_execute(ifft);//keep in mind there is missing factor 1/N after this step
  //truncate real part of src to be of length nt
  for(it = 0; it<sim->nt; it++) sim->wlt[it] = creal(tmp[it])/ntpow2;

  fname = "src_inverted.bin";
  if(sim->isrcpershot == 1){
    sprintf(number, "%04d", iproc);
    newfname = malloc(strlen(fname)+strlen(number)+1);
    strcpy(newfname, fname);
    strcat(newfname, number);

    fp = fopen(newfname,"wb");
    fwrite(sim->wlt, sim->nt*sizeof(float), 1, fp);
    fclose(fp);

    free(newfname);
  }else{
    if(iproc == 0){
      fp = fopen(fname,"wb");
      fwrite(sim->wlt, sim->nt*sizeof(float), 1, fp);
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

  if(sim->idat_vz == 1){
    free2float(sim->dobs_vz);
    free2float(sim->dcal_vz);
  }
  if(sim->idat_vx == 1) {
    free2float(sim->dobs_vx);
    free2float(sim->dcal_vx);
  }

}
