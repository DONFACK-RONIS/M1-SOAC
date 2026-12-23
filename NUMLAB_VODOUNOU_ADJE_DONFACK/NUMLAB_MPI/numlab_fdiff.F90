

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
! - Diffusion schemes (Fdiff)
! - Inputs:
!           - ifl_adv (integer)         : number of the advective scheme that should be used
!           - in      (integer)         : time-step indice in phi variable
!           - i       (integer)         : x indice in phi variable
!           - dtl     (double precision): time-step
!           - dx      (double precision): x grid-step
!           - nx      (integer)         : number of grid-points in the x-direction
!           - Mx      (double precision): Diffusivity in the x-direction
!           - phi     (double complex)  : array contening the approximate solution (Phi)
!
! - Outputs:
!           - numlab_fdiff (double complex): difdusion terme Fdiff
!
!
!******************************************************************************
!******************************************************************************

function numlab_fdiff(ifl_diff,in,i,dtl,dx,nx,imin,imax,nbc,Mx,phi)

implicit none

external         :: numlab_cyclic
integer          :: numlab_cyclic

double complex   :: numlab_fdiff

character*3      :: ifl_diff
integer          :: in,i,imin,imax,nx,nbc
integer          :: ip1,ip2,im1,im2
double precision :: dtl,dx,Mx
double complex   :: phi(imin-nbc:imax+nbc,0:2)


! Cyclic-conditions:
ip1 = numlab_cyclic(i+1,nx) ! i + 1 in cyclic domain
im1 = numlab_cyclic(i-1,nx) ! i - 1 in cyclic domain
ip2 = numlab_cyclic(i+2,nx) ! i + 1 in cyclic domain
im2 = numlab_cyclic(i-2,nx) ! i - 1 in cyclic domain

numlab_fdiff = 0.

if (ifl_diff == 'H') then
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Harmonic Diffusion Scheme:
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   numlab_fdiff = dtl * Mx * (phi(ip1,in)-2.*phi(i,in)+phi(im1,in))/dx**2

endif

end function numlab_fdiff
