subroutine get_interface(nstep)

use commondata

integer :: nstep
integer :: i,j,k,id,jd,kd
integer :: top(nx,nz,ny),s_drop(nx,nz,ny)
integer :: drop_count
double precision :: dx,dy,wz(nz),vol,deq
character(len=8) :: numfile


do j=1,ny
  do k=1,nz
    do i=1,nx
      if(phi(i,k,j).ge.0.0d0)then
        top(i,k,j)=1
      else
        top(i,k,j)=0
      endif
    enddo
  enddo
enddo

! cell volumes: uniform in x and y (periodic), trapezoidal weights in z (Chebyshev grid)
dx=x(2)-x(1)
dy=y(2)-y(1)
wz(1)=0.5d0*abs(z(2)-z(1))
wz(nz)=0.5d0*abs(z(nz)-z(nz-1))
do k=2,nz-1
  wz(k)=0.5d0*abs(z(k+1)-z(k-1))
enddo

! one file per step with the equivalent diameter of each drop, deq=(6V/pi)^(1/3), outer units
write(numfile,'(i8.8)') nstep
open(43,file='./output/deq_'//numfile//'.dat',form='formatted',status='replace')

drop_count=0

! flood fill algorithm
do jd=1,ny
 do kd=1,nz
  do id=1,nx
   if(top(id,kd,jd).gt.0)then
    drop_count=drop_count+1
    write(*,'(2x,a,i3,a)') 'New drop, ',drop_count,' drops'
    ! single drop part
    s_drop=0
    s_drop(id,kd,jd)=1
    ! flood fill algorithm
    call flood_fill(top,s_drop,id,jd,kd)
    ! remove drops already done from top
    top=top-s_drop
    ! drop volume and equivalent diameter
    vol=0.0d0
    do j=1,ny
      do k=1,nz
        do i=1,nx
          if(s_drop(i,k,j).eq.1) vol=vol+wz(k)
        enddo
      enddo
    enddo
    vol=vol*dx*dy
    deq=(6.0d0*vol/pi)**(1.0d0/3.0d0)
    write(43,'(e12.5)') deq
    ! new drop calculation
   endif
  enddo
 enddo
enddo

close(43,status='keep')

write(*,'(2x,a,i4)') 'Number of drops: ',drop_count
write(*,*)

open(42,file='./output/drop_count.dat',access='append',form='formatted',status='old')
 write(42,'(i16,2x,es16.6,2x,i16)') nstep,dble(nstep)*dt*re,drop_count
close(42,status='keep')

return
end

