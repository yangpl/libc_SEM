!===========================================================================
!create the acquisition file for toyxd_time
!Pengliang Yang,
!E-mail: pengliang.yang@univ-grenoble-alpes.fr
!==========================================================================
program createacqui
  implicit none

  real::xmin,xmax,zmin,zmax
  real::zsou,xsou,zrec,xrec
  real::xs1,xs2,dxs
  real::xr1,xr2,dxr
  real::off1,off2,doff
  character(len=80)::filename
  integer::recfixed
  integer::ns !number of sources
  integer::nr !number of receivers per source asigned by offset
  integer::is,ir

  filename='acqui'
  zmin=0.
  zmax=3000
  xmin=0.
  xmax=3200
  zsou=100
  zrec=105
  xs1=84
  xs2=3100
  dxs=90.
  recfixed=1
  off1=50.
  off2=3150
  doff=15

  print*,'Acquisition filename='
!  read(*,*) filename

  print *,'Model range: zmin,zmax,xmin,xmax'
!  read(*,*) zmin,zmax,xmin,xmax

  print *,'Depth of sources='
!  read(*,*) zsou
  if(zsou<zmin .or. zsou>zmax) then
     print *,'outside model range, exit'
     call exit(0)
  endif

  print *,'Depth of receivers='
!  read(*,*) zrec

  if(zrec<zmin .or. zrec>zmax) then
     print *,'outside model range, exit'
     call exit(0)
  endif

  print*,'Begin, End and Interval of source locations (real):'
!  read(*,*) xs1, xs2, dxs

  if(xs1<xmin .or. xs2>xmax) then
     print *,'outside model range, exit'
     call exit(0)
  endif
  ns=int((xs2-xs1)/dxs)+1
  print*,'Number of sources =',ns

  print *,"receivers fixed (=1) or moving (=0)"
!  read(*,*) recfixed

  print*,'Leftmost, Rightmost and Interval of offsets (real):'
!  read(*,*) off1, off2, doff

  !check wheather offset resides in the model or not
  if(recfixed==1 .and. (off1<xmin .or. off2>xmax)) then
     print *,'offset outside model range, exit'
     call exit(0)
  endif
  if(recfixed==0 .and.(xs1+off1<xmin .or. xs2+off2>xmax)) then
     print *,'offset outside model range, exit'
     call exit(0)
  endif
  nr=int((off2-off1)/doff)+1
  print*,'Number of offsets =',nr

  open(10,file=filename,status='replace')
  if(recfixed==1) then
     do is=1,ns
        !arithmetic progression to generate source locations
        xsou=xs1+(is-1)*dxs
        write(10,*) zsou,xsou,0,0,0,0 !source code=0

        do ir=1,nr
           !arithmetic progression to generate source locations
           xrec=off1+(ir-1)*doff
           write(10,*) zrec,xrec,0,0,0,1 !receiver code=1
        enddo
     enddo
  else
     do is=1,ns
        !arithmetic progression to generate source locations
        xsou=xs1+(is-1)*dxs
        write(10,*) zsou,xsou,0,0,0,0 !source code=0

        do ir=1,nr
           !arithmetic progression to generate source locations
           xrec=xsou+off1+(ir-1)*doff
           write(10,*) zrec,xrec,0,0,0,1 !receiver code=1
        enddo
     enddo
  endif
  close(10)
end program createacqui
