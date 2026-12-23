!******************************************************************************
!******************************************************************************
!
! NUMLAB : Partial Differential Equation (1D)
!          SPIKE1D
!
!
! Name(s):
! STUDENT1
! STUDENT2
!
!******************************************************************************
!
! - Spike (and Sine) configurations
! - Various advection & time-stepping schemes
!
!******************************************************************************
!******************************************************************************

program numlab

implicit none    ! No Implicit variables: all Fortran variables should be defined

!******************************************************************************
! PART A: Definition ==> Integer parameters & external functions
!******************************************************************************

external          :: numlab_cyclic
external          :: numlab_fadv,numlab_fdiff
integer           :: numlab_cyclic
double complex    :: numlab_fadv,numlab_fdiff

integer,parameter :: nt=250,nx=32

!******************************************************************************
! PART B: Definitions ==> Variables
!******************************************************************************

double precision  :: dt,U,dx,gamma,kx,pi,Mx
double complex    :: fadv,icpx
double complex    :: phi(1:nx,0:2),psi(1:nx),phi_1(1:nx,0:2),phi_2(1:nx,0:2)
double complex    :: q1(1:nx),q2(1:nx),q3(1:nx)
integer           :: it,i,ia,im1,ip1,n,nm1,np1,it_beg,inm

character * 6     :: ifl_time,ifl_adv,ifl_diff
character * 10    :: ifl_conf

!******************************************************************************
! PART C: Initializations
!******************************************************************************

!------------------------------------------------------------------------------
! Variables & Flags
!------------------------------------------------------------------------------

ifl_time         = "FW"
ifl_adv          = "C2"
ifl_diff         = "LW"
ifl_conf         = "WAVE1D"
dx               = 1.d0
dt               = 1.d0
U                = 0.1d0
Mx               = 0.01d0
gamma            = 0.1d0
icpx             = (0.,1.)
pi               = acos(-1.d0)
fadv             = 0.d0
psi              = 0.d0
phi              = 0.d0
it_beg           = 1

!------------------------------------------------------------------------------
! ASCII output: ID file
!------------------------------------------------------------------------------

! Id-file for post-treatments:
open(unit=10,file='OUTPUT/numlab_id.dat')
 write(10,*) dt
 write(10,*) nt
 write(10,*) dx
 write(10,*) nx
 write(10,*) ifl_conf
 write(10,*) ifl_time
 write(10,*) ifl_adv
 write(10,*) ifl_diff
close(10)

!------------------------------------------------------------------------------
! Prepare ASCII outputs
!------------------------------------------------------------------------------
! Open files & leave them open:
open(unit=10,file='OUTPUT/numlab_psi.dat')
open(unit=11,file='OUTPUT/numlab_phi.dat')

!------------------------------------------------------------------------------
! Initial conditions:
!   t=0     : it = 1  ==> initial conditions
!   t=0+dt  : it = 2  ==> Leap Frog     : initial conditions
!                         Other schemes : beginning of time-loop 
!   t=0+2dt : it = 3  ==> Leap Frog     : beginning of time-loop 
!------------------------------------------------------------------------------

it = 1

! Time steps for numerical approximation:
!   the following (0/1/2) indices correspond to the position of the "current"
!   time-steps in the array!
nm1 = 0
n   = 1
np1 = 2

if (ifl_conf == 'SPIKE1D') then
   !
   ! Spike configuration: psi(nx/2) = 1 
   !
   ia                 = int(nx/2)
   psi(ia)            = 1.d0
   phi(ia,n)          = 1.d0

elseif (ifl_conf == 'WAVE1D') then
   !
   ! Sine-wave configuration
   !
   kx = 2.*pi/(dx*float(nx)/4.) 
   do i = 1,nx
      psi(i)         = exp(icpx*kx*dx*float(i))
      phi(i,n)       = psi(i)
   enddo

endif

!------------------------------------------------------------------------------
! ASCII Outputs of initial conditions (it=n=1)
!------------------------------------------------------------------------------
do i = 1 , nx
   write(10,*) real(psi(i  )),imag(psi(i  ))
   write(11,*) real(phi(i,n)),imag(phi(i,n))
enddo

!------------------------------------------------------------------------------
! Initializes second time-step if LF scheme  (Méthode 2)
!------------------------------------------------------------------------------

!if (ifl_time == 'LF') then
!   it_beg = 2
!   it = 2

!   ! Semi-analytical solution at it = 2:

!   if (ifl_conf == 'SPIKE1D') then      ! Spike configuration: psi(nx/2+U.t) = 1
!      psi(ia) = 0.d0  ! Erases
!      ia      = numlab_cyclic( int((real(nx)/2*dx+U*dt*(real(it)-1.+1.))/dx) , nx ) ! Analytical solution for it+1 !
!      psi(ia) = 1.d0

!   elseif (ifl_conf == 'WAVE1D') then  ! Sine-Wave configuration
!      do i = 1 , nx-U*dtl*(-phi(ip2,in)+8*phi(ip1,in) &
!         psi(i) = exp(icpx*kx*(dx*float(i)-U*dt*(real(it)-1.+1.)))
!      enddo
!   endif
   
!   do i = 1 , nx
!      phi(i,nm1) = phi(i,n)
!      phi(i,n)   = phi(i,nm1) + numlab_fadv (ifl_adv ,nm1,i,dt,dx,nx,U ,phi) &
!                              + numlab_fdiff(ifl_diff,nm1,i,dt,dx,nx,Mx,phi)
!   enddo
   !------------------------------------------------------------------------------
   ! ASCII Outputs of initial conditions (it=n=2)
   !------------------------------------------------------------------------------
!   do i = 1 , nx
!      write(10,*) real(psi(i  )),imag(psi(i  ))
!      write(11,*) real(phi(i,n)),imag(phi(i,n))
!   enddo

!endif


!******************************************************************************
! PART D: ASCII Outputs to check initializations (no format specified)
!******************************************************************************

write(6,*)
write(6,*) '------------ NUM LAB --------------'
write(6,*) 'ifl_conf   = ',ifl_conf
write(6,*) 'ifl_time   = ',ifl_time
write(6,*) 'ifl_adv    = ',ifl_adv
write(6,*) 'ifl_diff   = ',ifl_diff
write(6,*)
write(6,*) 'dt         = ',dt
write(6,*) 'nt         = ',nt
write(6,*) 'dx         = ',dx
write(6,*) 'nx         = ',nx
write(6,*) 'gamma      = ',gamma
write(6,*) 'kx         = ',kx
write(6,*) 'kx/pi*dx   = ',kx/pi*dx
write(6,*) 
write(6,*) 'U          = ',U
write(6,*) 'Mx         = ',Mx
write(6,*)
write(6,*) 'Courant Numbers'
write(6,*) '   Advection  : ',U*dt/dx
write(6,*) '   Diffusion  : ',Mx*dt/dx**2
write(6,*) '------------ NUM LAB --------------'
write(6,*)

!******************************************************************************
! PART E: Computations
! PART F: ASCII Outputs in a file
!******************************************************************************

!------------------------------------------------------------------------------
! Time-Loop
!------------------------------------------------------------------------------
do it = it_beg , nt - 1

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Semi-analytical solution:
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   if (ifl_conf == 'SPIKE1D') then      ! Spike configuration: psi(nx/2+U.t) = 1
      psi(ia) = 0.d0  ! Erases
      ia      = numlab_cyclic( int((real(nx)/2*dx+U*dt*(real(it)-1.+1.))/dx) , nx ) ! Analytical solution for it+1 !
      psi(ia) = 1.d0

   elseif (ifl_conf == 'WAVE1D') then   ! Sine-Wave configuration
      do i = 1 , nx
         psi(i) = exp(icpx*kx*(dx*float(i)-U*dt*(real(it)-1.+1.)))
      enddo

   endif

   !--------------------------------------------------------------------------
   ! Space-Loop(s)
   !--------------------------------------------------------------------------
   do i = 1 , nx   ! First stage

      if (ifl_time == 'FW' .or. (ifl_time == 'LF' .and. it == 1 )) then
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         ! Approximate solution (FW scheme):
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         phi(i,np1) = phi(i,n) + numlab_fadv (ifl_adv ,n,i,dt,dx,nx,U ,phi) &
                               + numlab_fdiff(ifl_diff,n,i,dt,dx,nx,Mx,phi)

      elseif (ifl_time == 'LF') then
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         ! Approximate solution (LF scheme):
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
               phi(i,np1)=phi(i,nm1)+ numlab_fadv (ifl_adv ,n,i,  dt,dx,nx,U ,phi) &
                               + numlab_fdiff(ifl_diff,nm1,i,dt,dx,nx,Mx,phi)
               phi(i,n)=phi(i,n)+gamma*(phi(i,nm1)-2*phi(i,n)+phi(i,np1))

      elseif (ifl_time == 'RK3') then
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         ! Approximate solution (RK3 scheme, 1st stage): 
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            q1(i)=numlab_fadv (ifl_adv ,n,i,dt,dx,nx,U ,phi) &
                               + numlab_fdiff(ifl_diff,n,i,dt,dx,nx,Mx,phi)
            phi_1(i,n)=phi(i,n)+q1(i)/3
      endif
   enddo

   if (ifl_time == 'RK3') then
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Approximate solution (RK3 scheme, 2nd & 3rd stages): 
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
     do i = 1 , nx
            q2(i)=numlab_fadv (ifl_adv ,n,i,dt,dx,nx,U ,phi_1) &
                               + numlab_fdiff(ifl_diff,n,i,dt,dx,nx,Mx,phi_1)-&
                               5*q1(i)/9
            phi_2(i,n)=phi_1(i,n)+15*q2(i)/16
     enddo
      do i = 1 , nx-1
         q3(i)=numlab_fadv (ifl_adv ,n,i,2*dt,dx,nx,U ,phi_2) &
         + numlab_fdiff(ifl_diff,n,i,dt,dx,nx,Mx,phi_2)-&
         153*q2(i)/128
         phi(i,np1)=phi_2(i,n)+8*q3(i)/15
      enddo
   endif

   !--------------------------------------------------------------------------
   ! ASCII outputs
   !--------------------------------------------------------------------------

   do i = 1 , nx
      write(10,*) real(psi(i)),imag(psi(i))
      write(11,*) real(phi(i,np1)),imag(phi(i,np1))
   enddo

   !--------------------------------------------------------------------------
   ! Switch time-step
   !--------------------------------------------------------------------------
   inm = nm1
   nm1 = n 
   n   = np1
   np1 = inm

enddo  ! End of Time Loop

close(10)
close(11)

end 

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

function numlab_fadv(ifl_adv,in,i,dtl,dx,nx,U,phi)

implicit none

external         :: numlab_cyclic
integer          :: numlab_cyclic

double complex   :: numlab_fadv

character*3      :: ifl_adv
integer          :: in,i,nx
double precision :: dtl,dx,U
double complex   :: phi(1:nx,0:2)

integer          :: ip1,im1,ip2,im2

numlab_fadv = 0.

! Cyclic-conditions:
ip1 = numlab_cyclic(i+1,nx) ! i + 1 in cyclic domain
im1 = numlab_cyclic(i-1,nx) ! i - 1 in cyclic domain
ip2 = numlab_cyclic(i+2,nx)
im2 = numlab_cyclic(i-2,nx)

if (ifl_adv == 'C2') then
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Centered (C2) advection scheme:
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      numlab_fadv=-U*dtl*((phi(ip1,in)-phi(im1,in))/(2*dx))
   !numlab_fadv = 0.

elseif (ifl_adv == 'C4') then
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Centered (C4) advection scheme:
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      numlab_fadv=-U*dtl*(-phi(ip2,in)+8*phi(ip1,in) &
      -8*phi(im1,in)+(phi(im2,in))/(12*dx))
   !numlab_fadv =  0.

elseif(ifl_adv == 'UP1') then
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Upstream (UP1) advection scheme:
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   numlab_fadv =  -max(U,0.)*dtl*((phi(i,in)-phi(im1,in))/(dx)) &
   -min(U,0.)*dtl*((phi(ip1,in)-phi(i,in))/(dx))

elseif(ifl_adv == 'UP3') then
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Upstream (UP3) advection scheme:
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   numlab_fadv =-max (U,0.)*dtl*((2*phi(ip1,in)+3*phi(i,in)-6*phi(im1,in) +&
   phi(im2,in))/(6*dx)) -min (U,0.)*dtl*((-phi(ip2,in)+&
   6*phi(ip1,in)-3*phi(i,in)-2*phi(im1,in))/(6*dx))

endif

end function numlab_fadv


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

function numlab_fdiff(ifl_diff,in,i,dtl,dx,nx,Mx,phi)

implicit none

external         :: numlab_cyclic
integer          :: numlab_cyclic

double complex   :: numlab_fdiff

character*3      :: ifl_diff
integer          :: in,i,nx
double precision :: dtl,dx,Mx,U,dt
double complex   :: phi(1:nx,0:2)

integer          :: ip1,im1,ip2,im2,ip3,im3

! Cyclic-conditions:
ip1 = numlab_cyclic(i+1,nx) ! i + 1 in cyclic domain
im1 = numlab_cyclic(i-1,nx) ! i - 1 in cyclic domain
ip2 = numlab_cyclic(i+2,nx) ! i + 2 in cyclic domain
im2 = numlab_cyclic(i-2,nx) ! i - 2 in cyclic domain
ip3 = numlab_cyclic(i+3,nx) ! i + 3 in cyclic domain
im3 = numlab_cyclic(i-3,nx) ! i - 3 in cyclic domain

!numlab_fdiff = 0.
U=0.1
if (ifl_diff == 'H') then
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Harmonic Diffusion Scheme:
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   numlab_fdiff = Mx*dtl*((phi(ip1,in)-2.*phi(i,in) &
      +phi(im1,in))/(dx**2))
elseif (ifl_diff == 'H2') then
   numlab_fdiff = Mx*dtl*((-phi(ip2,in)+4*phi(ip1,in)-6*phi(i,in) &
      +4*phi(im1,in)-phi(im2,in))/(dx**4))
elseif (ifl_diff == 'H4') then
   numlab_fdiff = Mx*dtl*((phi(ip3,in)-6*phi(ip2,in)+15*phi(ip1,in)&
   -20*phi(i,in) +15*phi(im1,in)-6*phi(im2,in)+phi(im3,in))/(dx**6))
elseif (ifl_diff == 'LW') then
   numlab_fdiff = ((U**2*dtl)/2)*((phi(ip1,in)-2*phi(i,in)&
   +phi(im1,in))/(dx**2))
endif

end function numlab_fdiff
