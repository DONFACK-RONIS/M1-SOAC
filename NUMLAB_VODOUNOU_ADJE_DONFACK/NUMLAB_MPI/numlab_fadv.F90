!******************************************************************************
!******************************************************************************
!******************************************************************************
!
! NUM_LAB : Partial Differential Equation (1D)
!
!
! Name(s):
! STUDENT1
! STUDENT2
!
!******************************************************************************
!
!******************************************************************************
!
! - Advection schemes (Fadv)
! - Inputs:
!           - ifl_adv (integer)         : number of the advective scheme that should be used
!           - in      (integer)         : time-step indice in phi variable
!           - i       (integer)         : x indice in phi variable
!           - dtl     (double precision): time-step
!           - dx      (double precision): x grid-step
!           - nx      (integer)         : number of grid-points in the x-direction
!           - U       (double precision): x-advection velocity
!           - phi     (double complex)  : array contening the approximate solution (Phi)
!
! - Outputs:
!           - numlab_fadv (double complex): advection terme Fadv
!
!
!******************************************************************************
!******************************************************************************

function numlab_fadv(ifl_adv,in,i,dtl,dx,nx,imin,imax,nbc,U,phi)

implicit none

external         :: numlab_cyclic
integer          :: numlab_cyclic

double complex   :: numlab_fadv

character*3      :: ifl_adv
integer          :: in,i,imin,imax,nx,nbc
integer          :: ip1,ip2,im1,im2
double precision :: dtl,dx,U
double complex   :: phi(imin-nbc:imax+nbc,0:2)


numlab_fadv = 0.

! Cyclic-conditions:
ip1 = numlab_cyclic(i+1,nx) ! i + 1 in cyclic domain
im1 = numlab_cyclic(i-1,nx) ! i - 1 in cyclic domain
ip2 = numlab_cyclic(i+2,nx) ! i + 1 in cyclic domain
im2 = numlab_cyclic(i-2,nx) ! i - 1 in cyclic domain


if (ifl_adv == 'C2') then
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Centered (C2) advection scheme:
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   numlab_fadv =  - dtl * U * (phi(ip1,in)-phi(im1,in))/ (2.*dx)

elseif (ifl_adv == 'C4') then
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Centered (C4) advection scheme:
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   numlab_fadv =  - dtl * U * (-phi(ip2,in)+8.*phi(ip1,in)-8.*phi(im1,in)+phi(im2,in))/ (12.*dx)

elseif(ifl_adv == 'UP1') then
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Upstream (UP1) advection scheme:
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   numlab_fadv =  - dtl * max(U,0.) * (phi(i  ,in)-phi(im1,in))/ dx   &
                  - dtl * min(U,0.) * (phi(ip1,in)-phi(i  ,in))/ dx

elseif(ifl_adv == 'UP3') then
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Upstream (UP3) advection scheme:
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   numlab_fadv =  - dtl * max(U,0.) * (2.*phi(ip1,in)+3.*phi(i  ,in)-6.*phi(im1,in)+   phi(im2,in))/ (6.*dx)    &
                  - dtl * min(U,0.) * (-  phi(ip2,in)+6.*phi(ip1,in)-3.*phi(i ,in )-2.*phi(im1,in))/ (6.*dx) 

endif

end function numlab_fadv
