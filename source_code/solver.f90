subroutine solver(ntime)

use commondata
use a2a_buffers, only: work_alloc
use par_size
use sim_par
use velocity
use sterms
use grid
use phase_field
use surfactant
use temperature
use particle
use dual_grid

double precision, allocatable, save, dimension(:,:,:,:) :: s1,s2,s3,sphi,hphi,spsi,hpsi,stheta,htheta
! Work arrays: allocatable + save, NOT automatic (stack) arrays. With -gpu=mem:managed only
! allocatable data is in managed memory; an automatic array lives on the host stack and every
! OpenACC compute region that touches it copies it host<->device over PCIe (~270 MB per array
! at 2048x256x257 on 4 ranks): suspected cause of the 7 s/step on Vega.
double precision, allocatable, save, dimension(:,:,:,:) :: h1,h2,h3,h,omega

integer :: ntime

#define openaccflag openacccompflag
#define phiflag phicompflag
#define phicorflag phicorcompflag
#define psiflag psicompflag
#define tempflag tempcompflag
#define partflag particlecompflag
#define twowayc twowaycflag
#define boussinnesq boussinnesqcompflag
#define match_dens matched_density
#define expx expansionx
#define expy expansiony
#define expz expansionz
#define cpiflag cpicompflag


! persistent work arrays (allocated once, managed memory)
if(.not.allocated(h1))then
 allocate(h1(spx,nz,spy,2),h2(spx,nz,spy,2),h3(spx,nz,spy,2))
 allocate(h(spx,nz,spy,2),omega(spx,nz,spy,2))
endif

! flow part
if(rank.lt.flow_comm_lim)then
 call work_alloc(s1,spx,nz,spy,2)
 call work_alloc(s2,spx,nz,spy,2)
 call work_alloc(s3,spx,nz,spy,2)

 !$acc kernels
 s1=0.0d0
 s2=0.0d0
 s3=0.0d0
 !$acc end kernels

 ! u,v,w in physical space (dealiased): transformed here only for the first time step, then once
 ! per time step after the N-S solution. convective_ns, sterm_ch and sterm_temp all use these.
 ! (output and statistics transform the same, already chopped, uc,vc,wc: u,v,w do not change)
 if(ntime.eq.nstart+1)then
  call prof_push('S2P')
  call spectral_to_phys(uc,u,1)
  call prof_pop
  call prof_push('S2P')
  call spectral_to_phys(vc,v,1)
  call prof_pop
  call prof_push('S2P')
  call spectral_to_phys(wc,w,1)
  call prof_pop
 endif

 ! calculate convective terms of N-S equation and store them in s1,s2,s3
 call prof_push('convective_ns')
 call convective_ns(s1,s2,s3)
 call prof_pop

! add mean pressure gradient to S term
#if cpiflag == 0
#if match_dens == 2
  ! rescale NS equation if rhor > 1 for improved stability
  !$acc kernels
  s1=s1-sgradpx/rhor
  s2=s2-sgradpy/rhor
  !$acc end kernels
#else
  !$acc kernels
  s1=s1-sgradpx
  s2=s2-sgradpy
  !$acc end kernels
#endif
#elif cpiflag == 1
#if match_dens == 2
  ! rescale NS equation if rhor > 1 for improved stability
  !$acc kernels
  s1=s1-sgradpx*dabs(gradpx)/rhor
  s2=s2-sgradpy*dabs(gradpy)/rhor
  !$acc end kernels
#else
  !$acc kernels
  s1=s1-sgradpx*dabs(gradpx)
  s2=s2-sgradpy*dabs(gradpy)
  !$acc end kernels
#endif
#endif


! add non-linear part of phase field to N-S non-linear terms
#if phiflag == 1
 call prof_push('phi_non_linear')
 call phi_non_linear(s1,s2,s3)
 call prof_pop
#endif

! add temperature contribution to N-S non-linear terms (Boussinesq)
#if tempflag == 1
#if boussinnesq == 1
 ! write(*,*) grav*Ra/(16.0d0*Pr*Re**2)
 !$acc kernels
 s1=s1-grav(1)*Ra/(16.0d0*Pr*Re**2)*thetac
 s2=s2-grav(3)*Ra/(16.0d0*Pr*Re**2)*thetac
 s3=s3-grav(2)*Ra/(16.0d0*Pr*Re**2)*thetac
 !$acc end kernels
#endif
#endif

 ! time integration of the non-linear terms
 ! for first time step the code uses an explicit Euler algorithm,
 ! while from the second time step on an Adams-Bashforth algorithm
 if (ntime.eq.nstart+1)then
   call prof_push('euler')
   call euler(s1,s2,s3,h1,h2,h3)
   call prof_pop
 else
   call prof_push('adams_bashforth')
   call adams_bashforth(s1,s2,s3,h1,h2,h3)
   call prof_pop
 endif

!openACC: adding the useless +0.0d0, Memory movement on GPUs and there is performance gain
!Ignore the +0.0d0 if you are reading the code, it is only a computationl trick
!$acc kernels
 s1_o=s1 + 0.d0
 s2_o=s2 + 0.d0
 s3_o=s3 + 0.d0
!$acc end kernels

 ! (persistent work array, kept) deallocate(s1)
 ! (persistent work array, kept) deallocate(s2)
 ! (persistent work array, kept) deallocate(s3)

 ! add linear contribution to history term
 call prof_push('hist_term')
 call hist_term(h1,h2,h3,h)
 call prof_pop

 ! solve Helmholtz equation for w
 call prof_push('calculate_w')
 call calculate_w(h)
 call prof_pop

 ! solve Helmholtz equation for omega_z and store in h1
 call prof_push('calculate_omega')
 call calculate_omega(h1,h2,omega)
 call prof_pop

 ! calculate u,v from continuity and vorticity definition
 call prof_push('calculate_uv')
 call calculate_uv(omega,h1,h2)
 call prof_pop

 call chop_modes(uc)
 call chop_modes(vc)
 call chop_modes(wc)

 ! only if surfactant calculated on finer grid than phase field
#if expx != 1 || expy != 1 || expz != 1
 ! for phase field calculation
 call prof_push('S2P')
 call spectral_to_phys(uc,u,1)
 call prof_pop
 call prof_push('S2P')
 call spectral_to_phys(vc,v,1)
 call prof_pop
 call prof_push('S2P')
 call spectral_to_phys(wc,w,1)
 call prof_pop
 ! for surfactant calculation
 call prof_push('coarse2fine')
 call coarse2fine(uc,uc_fg)
 call prof_pop
 call prof_push('S2P_fg')
 call spectral_to_phys_fg(uc_fg,u_fg,1)
 call prof_pop
 call prof_push('coarse2fine')
 call coarse2fine(vc,vc_fg)
 call prof_pop
 call prof_push('S2P_fg')
 call spectral_to_phys_fg(vc_fg,v_fg,1)
 call prof_pop
 call prof_push('coarse2fine')
 call coarse2fine(wc,wc_fg)
 call prof_pop
 call prof_push('S2P_fg')
 call spectral_to_phys_fg(wc_fg,w_fg,1)
 call prof_pop
#else
 call prof_push('S2P')
 call spectral_to_phys(uc,u,1)
 call prof_pop
 call prof_push('S2P')
 call spectral_to_phys(vc,v,1)
 call prof_pop
 call prof_push('S2P')
 call spectral_to_phys(wc,w,1)
 call prof_pop
 !This is only a backup copy not used with ex* = 1, gpu code skip this part (strong slow down)
#if openaccflag == 0
  uc_fg=uc
  vc_fg=vc
  wc_fg=wc
  u_fg=u
  v_fg=v
  w_fg=w
#endif
#endif

 ! Cahn-Hilliard equation solution
#if phiflag == 1
 call work_alloc(sphi,spx,nz,spy,2)
 call work_alloc(hphi,spx,nz,spy,2)
 ! calculate non-linear terms of Cahn-Hilliard equation
 call prof_push('sterm_ch')
 call sterm_ch(sphi)
 call prof_pop

 if (ntime.eq.nstart+1)then
   call prof_push('euler_phi')
   call euler_phi(sphi,hphi)
   call prof_pop
 else
   call prof_push('adams_bashforth_phi')
   call adams_bashforth_phi(sphi,hphi)
   call prof_pop
 endif

 !$acc kernels
 sphi_o=sphi
 !$acc end kernels

 ! (persistent work array, kept) deallocate(sphi)

 ! history term
 !$acc kernels
 hphi=hphi+phic
 !$acc end kernels

 ! Solving Cahn-Hilliard equation, 4th order (phicor 0 to 6)
#if phicorflag != 7
 call prof_push('calculate_phi')
 call calculate_phi(hphi)
 call prof_pop
#endif 
! Solving Allen-Cahn equation, 2nd order (phicor 7 or 8)
#if (phicorflag == 7 || phicorflag == 8)
  call calculate_phi_ac(hphi)
#endif 

 ! (persistent work array, kept) deallocate(hphi)

 call chop_modes(phic)


 ! Cahn-Hilliard equation for surfactant
#if psiflag == 1
 call work_alloc(spsi,spxpsi,npsiz,spypsi,2)
 call work_alloc(hpsi,spxpsi,npsiz,spypsi,2)
 ! calculate non-linear terms of surfactant Cahn-Hilliard equation
 call sterm_surf(spsi)

 if (ntime.eq.nstart+1)then
   call euler_psi(spsi,hpsi)
 else
   call adams_bashforth_psi(spsi,hpsi)
 endif

 !$acc kernels
 spsi_o=spsi
 !$acc end kernels

 ! (persistent work array, kept) deallocate(spsi)

 !$acc kernels
 hpsi=hpsi+psic_fg
 !$acc end kernels


 call calculate_psi(hpsi)

 ! (persistent work array, kept) deallocate(hpsi)

 call chop_modes_fg(psic_fg)
#endif

! surfactant part executed only iff the phase field is activated
#endif


! Temperature transport equation
#if tempflag == 1
 call work_alloc(stheta,spx,nz,spy,2)
 call work_alloc(htheta,spx,nz,spy,2)

 ! calculate non-linear terms of temperature equation
 call sterm_temp(stheta)

 if (ntime.eq.nstart+1)then
   call euler_theta(stheta,htheta)
 else
   call adams_bashforth_theta(stheta,htheta)
 endif

 !$acc kernels
 stheta_o=stheta
 !$acc end kernels

 ! (persistent work array, kept) deallocate(stheta)

 ! assemble history term
 call hist_term_temp(htheta)

 call calculate_theta(htheta)

 ! (persistent work array, kept) deallocate(htheta)

 call chop_modes(thetac)
#endif
endif


! particle part
#if partflag == 1
if(rank.ge.leader)then
 call lagrangian_tracker
endif

call get_velocity

#if twowayc == 1
call get_2WCforces
#endif
#endif


return
end
