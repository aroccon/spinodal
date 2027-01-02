subroutine convective_ns(s1,s2,s3)

use commondata
use a2a_buffers, only: work_alloc
use velocity
use par_size
use wavenumber
use phase_field

double precision :: s1(spx,nz,spy,2), s2(spx,nz,spy,2), s3(spx,nz,spy,2)
double precision, allocatable, save, dimension(:,:,:) :: uu,uv,uw,vv,vw,ww
double precision, allocatable, save, dimension(:,:,:,:) :: uuc,uvc,uwc,vvc,vwc,wwc
double precision, allocatable, save, dimension(:,:,:,:) :: uucx,uvcy,uwcz, uvcx,vvcy,vwcz, uwcx,vwcy,wwcz
double precision :: phif


integer :: indx,indy
integer :: i,j,k

! u,v,w (dealiased) are already in physical space: see solver, they are updated after each
! Navier-Stokes solution (and before the first time step)

call prof_push('courant_check')
call courant_check(u,v,w)
call prof_pop

call work_alloc(uu,nx,fpz,fpy)
call work_alloc(uv,nx,fpz,fpy)
call work_alloc(uw,nx,fpz,fpy)
call work_alloc(vv,nx,fpz,fpy)
call work_alloc(vw,nx,fpz,fpy)
call work_alloc(ww,nx,fpz,fpy)

call work_alloc(uuc,spx,nz,spy,2)
call work_alloc(uvc,spx,nz,spy,2)
call work_alloc(uwc,spx,nz,spy,2)
call work_alloc(vvc,spx,nz,spy,2)
call work_alloc(vwc,spx,nz,spy,2)
call work_alloc(wwc,spx,nz,spy,2)


! form products uu,uv,uw, ...
!$acc parallel loop collapse(3)
do j=1,fpy
  do k=1,fpz
    do i=1,nx
      uu(i,k,j)=u(i,k,j)*u(i,k,j)
      uv(i,k,j)=u(i,k,j)*v(i,k,j)
      uw(i,k,j)=u(i,k,j)*w(i,k,j)
      vv(i,k,j)=v(i,k,j)*v(i,k,j)
      vw(i,k,j)=v(i,k,j)*w(i,k,j)
      ww(i,k,j)=w(i,k,j)*w(i,k,j)
    enddo
  enddo
enddo


! transform products uu,uv, ...  in spectral space
call prof_push('P2S')
call phys_to_spectral(uu,uuc,1)
call prof_pop
call prof_push('P2S')
call phys_to_spectral(uv,uvc,1)
call prof_pop
call prof_push('P2S')
call phys_to_spectral(uw,uwc,1)
call prof_pop
call prof_push('P2S')
call phys_to_spectral(vv,vvc,1)
call prof_pop
call prof_push('P2S')
call phys_to_spectral(vw,vwc,1)
call prof_pop
call prof_push('P2S')
call phys_to_spectral(ww,wwc,1)
call prof_pop

! (persistent work array, kept) deallocate(uu)
! (persistent work array, kept) deallocate(uv)
! (persistent work array, kept) deallocate(uw)
! (persistent work array, kept) deallocate(vv)
! (persistent work array, kept) deallocate(vw)
! (persistent work array, kept) deallocate(ww)


! take derivatives
call work_alloc(uucx,spx,nz,spy,2)
call work_alloc(uvcy,spx,nz,spy,2)
call work_alloc(uwcz,spx,nz,spy,2)
call work_alloc(uvcx,spx,nz,spy,2)
call work_alloc(vvcy,spx,nz,spy,2)
call work_alloc(vwcz,spx,nz,spy,2)
call work_alloc(uwcx,spx,nz,spy,2)
call work_alloc(vwcy,spx,nz,spy,2)
call work_alloc(wwcz,spx,nz,spy,2)

! x derivatives
indx=cstart(1)
!$acc parallel loop
do i=1,spx
  uucx(i,:,:,1)=-uuc(i,:,:,2)*kx(indx+i)
  uucx(i,:,:,2)=uuc(i,:,:,1)*kx(indx+i)
  uvcx(i,:,:,1)=-uvc(i,:,:,2)*kx(indx+i)
  uvcx(i,:,:,2)=uvc(i,:,:,1)*kx(indx+i)
  uwcx(i,:,:,1)=-uwc(i,:,:,2)*kx(indx+i)
  uwcx(i,:,:,2)=uwc(i,:,:,1)*kx(indx+i)
enddo


! y derivatives
indy=cstart(3)
!$acc parallel loop
do j=1,spy
  uvcy(:,:,j,1)=-uvc(:,:,j,2)*ky(indy+j)
  uvcy(:,:,j,2)=uvc(:,:,j,1)*ky(indy+j)
  vvcy(:,:,j,1)=-vvc(:,:,j,2)*ky(indy+j)
  vvcy(:,:,j,2)=vvc(:,:,j,1)*ky(indy+j)
  vwcy(:,:,j,1)=-vwc(:,:,j,2)*ky(indy+j)
  vwcy(:,:,j,2)=vwc(:,:,j,1)*ky(indy+j)
enddo


! z derivatives
call dz(uwc,uwcz)
call dz(vwc,vwcz)
call dz(wwc,wwcz)



! (persistent work array, kept) deallocate(uuc)
! (persistent work array, kept) deallocate(uvc)
! (persistent work array, kept) deallocate(uwc)
! (persistent work array, kept) deallocate(vvc)
! (persistent work array, kept) deallocate(vwc)
! (persistent work array, kept) deallocate(wwc)


! form non linear terms
!$acc kernels
s1=-(uucx+uvcy+uwcz)
s2=-(uvcx+vvcy+vwcz)
s3=-(uwcx+vwcy+wwcz)
!$acc end kernels

! (persistent work array, kept) deallocate(uucx)
! (persistent work array, kept) deallocate(uvcy)
! (persistent work array, kept) deallocate(uwcz)
! (persistent work array, kept) deallocate(uvcx)
! (persistent work array, kept) deallocate(vvcy)
! (persistent work array, kept) deallocate(vwcz)
! (persistent work array, kept) deallocate(uwcx)
! (persistent work array, kept) deallocate(vwcy)
! (persistent work array, kept) deallocate(wwcz)


! conditional compilation, add phase variable contribution for non-matched densities
#define match_dens matched_density
#define phiflag phicompflag
#if phiflag == 1
#if match_dens != 1
! case for non-matched densities

call work_alloc(uu,nx,fpz,fpy)
call work_alloc(vv,nx,fpz,fpy)
call work_alloc(ww,nx,fpz,fpy)

call prof_push('S2P')
call spectral_to_phys(s1,uu,1)
call prof_pop
call prof_push('S2P')
call spectral_to_phys(s2,vv,1)
call prof_pop
call prof_push('S2P')
call spectral_to_phys(s3,ww,1)
call prof_pop

call prof_push('S2P')
call spectral_to_phys(phic,phi,1)
call prof_pop

#if match_dens == 2
!$acc parallel loop collapse(3)
do j=1,fpy
  do k=1,fpz
    do i=1,nx
! phi filtered to remove overshooting when calculating rho
      phif=min(1.0d0,max(-1.0d0,phi(i,k,j)))
      uu(i,k,j)=(1.0d0+0.5d0*(1.0d0/rhor-1.0d0)*(1.0d0-phif))*uu(i,k,j)
      vv(i,k,j)=(1.0d0+0.5d0*(1.0d0/rhor-1.0d0)*(1.0d0-phif))*vv(i,k,j)
      ww(i,k,j)=(1.0d0+0.5d0*(1.0d0/rhor-1.0d0)*(1.0d0-phif))*ww(i,k,j)
    enddo
  enddo
enddo
#else
!$acc parallel loop collapse(3)
do j=1,fpy
  do k=1,fpz
    do i=1,nx
! phi filtered to remove overshooting when calculating rho
      phif=min(1.0d0,max(-1.0d0,phi(i,k,j)))
      uu(i,k,j)=(1.0d0+0.5d0*(rhor-1.0d0)*(phif+1.0d0))*uu(i,k,j)
      vv(i,k,j)=(1.0d0+0.5d0*(rhor-1.0d0)*(phif+1.0d0))*vv(i,k,j)
      ww(i,k,j)=(1.0d0+0.5d0*(rhor-1.0d0)*(phif+1.0d0))*ww(i,k,j)
    enddo
  enddo
enddo
#endif

call prof_push('P2S')
call phys_to_spectral(uu,s1,1)
call prof_pop
call prof_push('P2S')
call phys_to_spectral(vv,s2,1)
call prof_pop
call prof_push('P2S')
call phys_to_spectral(ww,s3,1)
call prof_pop

! (persistent work array, kept) deallocate(uu)
! (persistent work array, kept) deallocate(vv)
! (persistent work array, kept) deallocate(ww)

#endif
#endif

return
end
