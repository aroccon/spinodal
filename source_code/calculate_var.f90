subroutine calculate_w(h)

use commondata
use a2a_buffers, only: work_alloc
use par_size
use wavenumber
use velocity
use sim_par
use velocity

double precision :: beta2(spx,spy),k2l(spx,spy)
double precision :: h(spx,nz,spy,2)
double precision, allocatable, save :: dw1(:,:,:,:),dw2(:,:,:),dw3(:,:,:)
double precision, allocatable, save :: ddw1(:,:,:,:),ddw2(:,:,:),ddw3(:,:,:)
double precision, allocatable, save, dimension(:,:) :: a11,a12,a21,a22,fr1,fr2,fc1,fc2
double precision, allocatable, save :: A(:,:,:),B(:,:,:)
double precision :: det
double precision :: t1,t2,t3,t4

integer :: i,j,k

!$acc kernels
h=h/gamma
!$acc end kernels

!$acc parallel loop collapse(2)
do j=1,spy
  do i=1,spx
    beta2(i,j)=(1.0d0+gamma*k2(i+cstart(1),j+cstart(3)))/gamma
    k2l(i,j)=k2(i+cstart(1),j+cstart(3))
  enddo
enddo

! solve Helmholtz equation for auxiliary variable
call helmholtz(h,beta2,p_w,q_w,r_w,zp)

! solve Helmholtz equation for w_1 (see notes)
call helmholtz(h,k2l,p_w,q_w,r_w,zp)


! calculate first derivative of w_1,w_2,w_3 along z
call work_alloc(dw1,spx,nz,spy,2)
call work_alloc(dw2,spx,nz,spy)
call work_alloc(dw3,spx,nz,spy)
call dz(h,dw1)
call dz_red(wa2,dw2)
call dz_red(wa3,dw3)


! set boundary conditions, compile.sh takes care of substituting
! correct values for conditional compilation
#define bc_up boundary_conditions_up
#define bc_down boundary_conditions_down
! solve system:
!  _       _   _ _   _         _
! | a11 a12 |*| A |=| fr1+i*fc1 |
! |_a21 a22_| |_B_| |_fr2+i*fc1_|
!
! fr1,fr2 are the real part, fc1,fc2 the imaginary part, A,B are complex valued


call work_alloc(a11,spx,spy)
call work_alloc(a12,spx,spy)
call work_alloc(a21,spx,spy)
call work_alloc(a22,spx,spy)
call work_alloc(fr1,spx,spy)
call work_alloc(fr2,spx,spy)
call work_alloc(fc1,spx,spy)
call work_alloc(fc2,spx,spy)

call work_alloc(ddw1,spx,nz,spy,2)
call work_alloc(ddw2,spx,nz,spy)
call work_alloc(ddw3,spx,nz,spy)

! lower boundary: z=-1
#if bc_down==0
! no-slip at z=-1
! one kernel: each (i,j) sums over k on the GPU (same terms and order as the
! array-syntax version, which ran the k loop on the host with 4 kernels per k)
!$acc parallel loop collapse(2) private(t1,t2,t3,t4)
do j=1,spy
 do i=1,spx
  t1=0.5d0*dw2(i,1,j)
  t2=0.5d0*dw3(i,1,j)
  t3=0.5d0*dw1(i,1,j,1)
  t4=0.5d0*dw1(i,1,j,2)
  do k=2,nz
   ! -1**(k-1) needed to evaluate derivative at boundary, see Canuto et al. 2006, pag. 85
   t1=t1+(zp(1))**(k-1)*dw2(i,k,j)
   t2=t2+(zp(1))**(k-1)*dw3(i,k,j)
   t3=t3+(zp(1))**(k-1)*dw1(i,k,j,1)
   t4=t4+(zp(1))**(k-1)*dw1(i,k,j,2)
  enddo
  a11(i,j)=t1
  a12(i,j)=t2
  fr1(i,j)=t3
  fc1(i,j)=t4
 enddo
enddo
#else
! free-slip at z=-1
call dz(dw1,ddw1)
call dz_red(dw2,ddw2)
call dz_red(dw3,ddw3)
! one kernel: each (i,j) sums over k on the GPU (same terms and order as the
! array-syntax version, which ran the k loop on the host with 4 kernels per k)
!$acc parallel loop collapse(2) private(t1,t2,t3,t4)
do j=1,spy
 do i=1,spx
  t1=0.5d0*ddw2(i,1,j)
  t2=0.5d0*ddw3(i,1,j)
  t3=0.5d0*ddw1(i,1,j,1)
  t4=0.5d0*ddw1(i,1,j,2)
  do k=2,nz
   t1=t1+(zp(1))**(k-1)*ddw2(i,k,j)
   t2=t2+(zp(1))**(k-1)*ddw3(i,k,j)
   t3=t3+(zp(1))**(k-1)*ddw1(i,k,j,1)
   t4=t4+(zp(1))**(k-1)*ddw1(i,k,j,2)
  enddo
  a11(i,j)=t1
  a12(i,j)=t2
  fr1(i,j)=t3
  fc1(i,j)=t4
 enddo
enddo
#endif


! upper boundary: z=+1
#if bc_up==0
! no-slip at z=+1
! one kernel: each (i,j) sums over k on the GPU (same terms and order as the
! array-syntax version, which ran the k loop on the host with 4 kernels per k)
!$acc parallel loop collapse(2) private(t1,t2,t3,t4)
do j=1,spy
 do i=1,spx
  t1=0.5d0*dw2(i,1,j)
  t2=0.5d0*dw3(i,1,j)
  t3=0.5d0*dw1(i,1,j,1)
  t4=0.5d0*dw1(i,1,j,2)
  do k=2,nz
   t1=t1+dw2(i,k,j)
   t2=t2+dw3(i,k,j)
   t3=t3+dw1(i,k,j,1)
   t4=t4+dw1(i,k,j,2)
  enddo
  a21(i,j)=t1
  a22(i,j)=t2
  fr2(i,j)=t3
  fc2(i,j)=t4
 enddo
enddo
#else
! free-slip at z=+1
call dz(dw1,ddw1)
call dz_red(dw2,ddw2)
call dz_red(dw3,ddw3)
! one kernel: each (i,j) sums over k on the GPU (same terms and order as the
! array-syntax version, which ran the k loop on the host with 4 kernels per k)
!$acc parallel loop collapse(2) private(t1,t2,t3,t4)
do j=1,spy
 do i=1,spx
  t1=0.5d0*ddw2(i,1,j)
  t2=0.5d0*ddw3(i,1,j)
  t3=0.5d0*ddw1(i,1,j,1)
  t4=0.5d0*ddw1(i,1,j,2)
  do k=2,nz
   t1=t1+ddw2(i,k,j)
   t2=t2+ddw3(i,k,j)
   t3=t3+ddw1(i,k,j,1)
   t4=t4+ddw1(i,k,j,2)
  enddo
  a21(i,j)=t1
  a22(i,j)=t2
  fr2(i,j)=t3
  fc2(i,j)=t4
 enddo
enddo
#endif


! (persistent work array, kept) deallocate(dw1)
! (persistent work array, kept) deallocate(dw2)
! (persistent work array, kept) deallocate(dw3)
! (persistent work array, kept) deallocate(ddw1)
! (persistent work array, kept) deallocate(ddw2)
! (persistent work array, kept) deallocate(ddw3)

! calculate complex valued coefficients A,B
call work_alloc(A,spx,spy,2)
call work_alloc(B,spx,spy,2)

!$acc parallel loop collapse(2)
do j=1,spy
  do i=1,spx
    det=(a11(i,j)*a22(i,j)-a21(i,j)*a12(i,j))
    A(i,j,1)=(-a22(i,j)*fr1(i,j)+a12(i,j)*fr2(i,j))/det
    A(i,j,2)=(-a22(i,j)*fc1(i,j)+a12(i,j)*fc2(i,j))/det
    B(i,j,1)=(a21(i,j)*fr1(i,j)-a11(i,j)*fr2(i,j))/det
    B(i,j,2)=(a21(i,j)*fc1(i,j)-a11(i,j)*fc2(i,j))/det
  enddo
enddo


! (persistent work array, kept) deallocate(a11)
! (persistent work array, kept) deallocate(a12)
! (persistent work array, kept) deallocate(a21)
! (persistent work array, kept) deallocate(a22)
! (persistent work array, kept) deallocate(fr1)
! (persistent work array, kept) deallocate(fr2)
! (persistent work array, kept) deallocate(fc1)
! (persistent work array, kept) deallocate(fc2)


! calculate w
!$acc parallel loop collapse(3)
do k=1,nz
  do j=1,spy
    do i=1,spx
      wc(i,k,j,1)=h(i,k,j,1)+A(i,j,1)*wa2(i,k,j)+B(i,j,1)*wa3(i,k,j)
      wc(i,k,j,2)=h(i,k,j,2)+A(i,j,2)*wa2(i,k,j)+B(i,j,2)*wa3(i,k,j)
    enddo
  enddo
enddo

! (persistent work array, kept) deallocate(A)
! (persistent work array, kept) deallocate(B)


! set zero mode for w (k^2=0)
if(rank.eq.0)then
  wc(1,:,1,1)=0.0d0
  wc(1,:,1,2)=0.0d0
endif


return
end

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine calculate_uv(omega,h1,h2)
! calculate u,v from the definition of vorticity and the
! continuity equation (w, omega_z already known at this step)

use commondata
use par_size
use wavenumber
use velocity
use sim_par

double precision, dimension(spx,nz,spy,2) :: omega,h1,h2
! Work arrays: allocatable + save, NOT automatic (stack) arrays. With -gpu=mem:managed only
! allocatable data is in managed memory; an automatic array lives on the host stack and every
! OpenACC compute region that touches it copies it host<->device over PCIe (~270 MB per array
! at 2048x256x257 on 4 ranks): suspected cause of the 7 s/step on Vega.
double precision, allocatable, save, dimension(:,:,:,:) :: dw
double precision, allocatable, dimension(:) :: tempu,tempv
double precision :: beta

integer :: i,j,k

if(.not.allocated(dw)) allocate(dw(spx,nz,spy,2))

call dz(wc,dw)

!$acc parallel loop collapse(3)
do j=1,spy
  do k=1,nz
    do i=1,spx
      uc(i,k,j,1)=(-ky(j+cstart(3))*omega(i,k,j,2)-kx(i+cstart(1))*dw(i,k,j,2))/k2(i+cstart(1),j+cstart(3))
      uc(i,k,j,2)=(ky(j+cstart(3))*omega(i,k,j,1)+kx(i+cstart(1))*dw(i,k,j,1))/k2(i+cstart(1),j+cstart(3))
      vc(i,k,j,1)=(kx(i+cstart(1))*omega(i,k,j,2)-ky(j+cstart(3))*dw(i,k,j,2))/k2(i+cstart(1),j+cstart(3))
      vc(i,k,j,2)=(-kx(i+cstart(1))*omega(i,k,j,1)+ky(j+cstart(3))*dw(i,k,j,1))/k2(i+cstart(1),j+cstart(3))
    enddo
  enddo
enddo


! set value for k^2=0
if(rank.eq.0)then
  allocate(tempu(nz))
  allocate(tempv(nz))

  !$acc kernels
  tempu(:)=-h1(1,:,1,1)/gamma
  tempv(:)=-h2(1,:,1,1)/gamma
  beta=1.0d0/gamma
  !$acc end kernels

  call helmholtz_rred(tempu,beta,p_u,q_u,r_u,zp)
  call helmholtz_rred(tempv,beta,p_v,q_v,r_v,zp)

  !$acc kernels
  uc(1,:,1,1)=tempu(:)
  vc(1,:,1,1)=tempv(:)
  !$acc end kernels

  deallocate(tempu)
  deallocate(tempv)

  ! set imaginary part to 0
  !$acc kernels
  uc(1,:,1,2) = 0.d0
  vc(1,:,1,2) = 0.d0
  !$acc end kernels
endif

return
end

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine calculate_omega(h1,h2,omega)

use commondata
use par_size
use sim_par
use velocity
use wavenumber

double precision, dimension(spx,nz,spy,2) :: h1,h2,omega
double precision, dimension(spx,spy) :: beta2
integer :: i,j


! set up RHS for Helmholtz equation and store it in omega
!$acc parallel loop
do i=1,spx
  omega(i,:,:,1)=-kx(i+cstart(1))*h2(i,:,:,2)
  omega(i,:,:,2)=kx(i+cstart(1))*h2(i,:,:,1)
enddo
!$acc parallel loop
do j=1,spy
  omega(:,:,j,1)=omega(:,:,j,1)+ky(j+cstart(3))*h1(:,:,j,2)
  omega(:,:,j,2)=omega(:,:,j,2)-ky(j+cstart(3))*h1(:,:,j,1)
enddo

!$acc kernels
omega=-omega/gamma
!$acc end kernels

! set coefficient for LHS omega_z
!$acc parallel loop collapse(2)
do j=1,spy
  do i=1,spx
    beta2(i,j)=(1.0d0+gamma*k2(i+cstart(1),j+cstart(3)))/gamma
  enddo
enddo


! call Helmholtz solver
! omega_z will be saved in omega in output, omega is the RHS of the equation in input
call helmholtz(omega,beta2,p_o,q_o,r_o,zp)


return
end

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine calculate_phi(hphi)
! Standard solver for CH, 4th order equation

use commondata
use par_size
use phase_field
use sim_par
use wavenumber

double precision :: hphi(spx,nz,spy,2),beta2(spx,spy)

integer :: i,j

!$acc kernels
hphi=hphi*pe/(dt*ch**2)
!$acc end kernels

!$acc parallel loop collapse(2)
do j=1,spy
  do i=1,spx
    beta2(i,j)=k2(i+cstart(1),j+cstart(3))+s_coeff/(2.0d0*ch**2)
  enddo
enddo

! solve for auxiliary variable
call helmholtz(hphi,beta2,[0.0d0,0.0d0],[1.0d0,1.0d0],[0.0d0,0.0d0],zp)


! solve for phi
call helmholtz(hphi,beta2,[0.0d0,0.0d0],[1.0d0,1.0d0],[0.0d0,0.0d0],zp)

!$acc kernels
phic=hphi
!$acc end kernels

return
end

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine calculate_phi_ac(hphi)
! Solver for 2nd order phase-field method based on Allen-Cahn, 2nd order equation
! Reference: https://doi.org/10.1016/j.jcp.2020.109918

use commondata
use par_size
use phase_field
use sim_par
use wavenumber
  
double precision :: hphi(spx,nz,spy,2),beta2(spx,spy),gammaphi
  
integer :: i,j
  
gammaphi=dt*dsqrt(2.0d0)*ch/Pe

!$acc kernels
hphi=-hphi/gammaphi
!$acc end kernels
  
!$acc parallel loop collapse(2)
do j=1,spy
  do i=1,spx
    beta2(i,j)=1.0d0/gammaphi+k2(i+cstart(1),j+cstart(3))
  enddo
enddo
  
! solve for phi
call helmholtz(hphi,beta2,[0.0d0,0.0d0],[1.0d0,1.0d0],[0.0d0,0.0d0],zp)
  
!$acc kernels
phic=hphi
!$acc end kernels
  
return
end
  
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine calculate_psi(hpsi)

use commondata
use par_size
use surfactant
use sim_par
use wavenumber
use dual_grid

double precision :: hpsi(spxpsi,npsiz,spypsi,2),beta2(spxpsi,spypsi),gammapsi

integer :: i,j

gammapsi=dt*P_i/pe_psi

!$acc kernels
hpsi=-hpsi/gammapsi
!$acc end kernels

!$acc kernels
do j=1,spypsi
  do i=1,spxpsi
    beta2(i,j)=1.0d0/gammapsi+k2psi(i+cstartpsi(1),j+cstartpsi(3))
  enddo
enddo
!$acc end kernels

call helmholtz_fg(hpsi,beta2,[0.0d0,0.0d0],[1.0d0,1.0d0],[0.0d0,0.0d0],zp)

!$acc kernels
psic_fg=hpsi
!$acc end kernels


return
end

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine calculate_theta(htheta)

use commondata
use par_size
use sim_par
use wavenumber
use temperature

double precision :: htheta(spx,nz,spy,2),tmp(nz)
double precision :: gammatheta,beta2(spx,spy)

integer :: i,j

! to fix: to be coehrent with the notation (see psi, phi_ac) this should be defined as the opposite, also htheta is divided by gammatheta in hist_term_temp.f90 and not here
gammatheta=Re*Pr/dt

!$acc parallel loop collapse(2)
do j=1,spy
  do i=1,spx
    beta2(i,j)=k2(i+cstart(1),j+cstart(3))+gammatheta
  enddo
enddo

!$acc kernels
tmp=htheta(1,:,1,1)
!$acc end kernels

call helmholtz(htheta,beta2,p_theta,q_theta,[0.0d0,0.0d0],zp)

!$acc kernels
thetac=htheta
!$acc end kernels

if(rank.eq.0)then
 call helmholtz_rred(tmp,beta2(1,1),p_theta,q_theta,r_theta,zp)
 !$acc kernels
 thetac(1,:,1,1)=tmp
 !$acc end kernels
endif



return
end
