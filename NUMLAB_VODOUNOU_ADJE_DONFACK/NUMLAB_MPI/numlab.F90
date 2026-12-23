!******************************************************************************
!******************************************************************************
!
!         NUMLAB : Partial Differential Equation (1D)
!                  NUMLAB_MPI
!
!
!                        ! SOLUTION FILE !
!
!******************************************************************************
!
! - Spike (and Sine) configurations
! - Various advection & time-stepping schemes
! - Netcdf outputs and MPI configurations.
!
!******************************************************************************
!******************************************************************************

program numlab 

!******************************************************************************
! PART A1: Fortran Module
!          Variables and pamaeters are declared in modules.
!******************************************************************************

! NUMLAB MPI variables:
#ifdef NUMLAB_MPI
use numlab_module_MPI
#endif

! Netcdf Module: 
#ifdef NUMLAB_NETCDF
 use numlab_module_netcdf
#endif

! Numlab Module:
use numlab_module_variables

implicit none    ! No Implicit variables: all Fortran variables should be defined

!******************************************************************************
! PART A2: Definition ==> external functions
!******************************************************************************

external          :: numlab_cyclic
external          :: numlab_fadv,numlab_fdiff
integer           :: numlab_cyclic
double complex    :: numlab_fadv,numlab_fdiff
double complex    :: phi_sum, phi_sum_mpi

!******************************************************************************
! PART B: Definitions ==> Variables
!******************************************************************************

! Included in Fortran module numlab_variables

!******************************************************************************
! PART C: Initializations
!******************************************************************************

!------------------------------------------------------------------------------
! Variables & Flags
!
! Open boundary conditions:
!   ifl_obc = "NO"  : no Open Boundary Condition (cyclic with ip2, im1... tric),
!           = "CYC" : Cyclic OBC,
!           = "NEU" : Neumann OBC,
!           = "DIR" : Dirichlet OBC,
!           = "RAD" : Radiative (Orlansly-like) OBC.
!------------------------------------------------------------------------------

ifl_time         = "LF"
ifl_adv          = "C2"
ifl_diff         = "--"
ifl_conf         = "WAVE1D"
ifl_obc(1)       = "NO"
ifl_obc(2)       = "NO"

!------------------------------------------------------------------------------
! MPI initializations
!------------------------------------------------------------------------------
#ifdef NUMLAB_MPI
call numlab_MPI_init 
#endif

!------------------------------------------------------------------------------
! Domain size: bc = number of points along each lateral boundaries.
!------------------------------------------------------------------------------

if (ifl_obc(1) == "NO" .or. ifl_obc(2) == "NO") then
    nbc = 0
    ifl_obc(1) = "NO"
    ifl_obc(2) = "NO"
else
    nbc = 2
endif

!------------------------------------------------------------------------------
! allocate Array to the local domain size
!------------------------------------------------------------------------------

allocate( phi(imin-nbc:imax+nbc,0:2) )
allocate( psi(imin-nbc:imax+nbc) )
allocate( q1 (imin-nbc:imax+nbc) )
allocate( q2 (imin-nbc:imax+nbc) )
allocate( q3 (imin-nbc:imax+nbc) )

!------------------------------------------------------------------------------
! Initializations
!------------------------------------------------------------------------------

dx               = 1.d0
dt               = 1.d0
U                = 0.1d0
Mx               = 1.d-2
gamma            = 0.1d0
icpx             = (0.,1.)
pi               = acos(-1.d0)
fadv             = 0.d0
psi              = 0.d0
phi              = 0.d0
it_beg           = 1
phi(:,:)         = (0d00, 0.d00)

if (ifl_conf == "WAVE1D") then
 relax_psi(1)   = 0.5D0
 relax_psi(2)   = 0.1D0
else
 relax_psi(1)   = 0.D0
 relax_psi(2)   = 0.D0
endif

!------------------------------------------------------------------------------
! ASCII output: ID file
!------------------------------------------------------------------------------

! Id-file for post-treatments:
! Only one precess (process #0) write the global file
if (mpirank == 0 ) then
    call numlab_output_ascii(1,-1)
endif

!------------------------------------------------------------------------------
! Prepare ASCII outputs
!------------------------------------------------------------------------------

call numlab_output_ascii(0,-1)

!------------------------------------------------------------------------------
! Open ASCII output files
!------------------------------------------------------------------------------

open(unit=lunit1,file=fileout1)
open(unit=lunit2,file=fileout2)

!------------------------------------------------------------------------------
! Initial conditions:
!   t=0     : it = 1  ==> initial conditions
!   t=0+dt  : it = 2  ==> Leap Frog     : initial conditions
!                         Other schemes : beginning of time-loop 
!   t=0+2dt : it = 3  ==> Leap Frog     : beginning of time-loop 
!------------------------------------------------------------------------------

it = 1

!------------------------------------------------------------------------------
! Time steps for numerical approximation:
!   the following (0/1/2) indices correspond to the position of the "current"
!   time-steps in the array!
!------------------------------------------------------------------------------
nm1 = 2
n   = 0
np1 = 1

if (ifl_conf == 'SPIKE1D') then
    !
    ! Spike configuration: psi(nx/2) = 1 
    !
    if (nbc==0) then
        ia         = numlab_cyclic( int((real(nx)/2*dx+U*dt*(real(it)-1.+1.))/dx) , nx ) ! Analytical solution for it+1 !
        psi(ia)    = 1.d0
        phi(ia,n)  = 1.d0
    else
        ia         = int(nx/2)
        if ( (ia >= imin).and.(ia <= imax) ) then
            psi(ia)     = 1.d0
            phi(ia,np1) = 1.d0
        endif
    endif

elseif (ifl_conf == 'WAVE1D') then
   !
   ! Sine-wave configuration
   !
   kx = 2.*pi/(dx*float(nx)/4.) 
   do i = imin-nbc, imax+nbc
      psi(i)         = exp(icpx*kx*dx*float(i))
    ! psi(i)         = real(exp(icpx*kx*dx*float(i)))
   enddo
   do i = imin-nbc, imax+nbc
      phi(i,np1)       = psi(i)
   enddo

endif

!*************************************************
! Exchange Ghost Cells
!*************************************************  
#ifdef NUMLAB_MPI
 call numlab_MPI_exchange(ifl_obc,phi(:,np1),imin,imax,nbc,nx)
#endif
!*************************************************

!------------------------------------------------------------------------------
! ASCII Outputs of initial conditions (it=n=1)
!------------------------------------------------------------------------------
call numlab_output_ascii(10,np1)

#ifdef NUMLAB_NETCDF
 call numlab_output_netcdf(1)
#endif

!------------------------------------------------------------------------------
! Initializes second time-step if LF scheme:
!------------------------------------------------------------------------------

if (ifl_time == 'LF') then
   it_beg = 2
   it = it + 1
   
   !--------------------------------------------------------------------------
   ! Switch time-step
   !--------------------------------------------------------------------------
 
   nm1 = n 
   n   = np1
   np1 = nm1  

   ! Semi-analytical solution at it = 2:

    if (ifl_conf == 'SPIKE1D') then      ! Spike configuration: psi(nx/2+U.t) = 1
      psi(ia) = 0.d0  ! Erases

      if (nbc==0) then
       ia      = numlab_cyclic( int((real(nx)/2*dx+U*dt*(real(it)-1.+1.))/dx) , nx ) ! Analytical solution for it+1 !
      else
       if ( (ia >= imin).and.(ia <= imax) ) then
        ia    =  int((real(nx)/2*dx+U*dt*(real(it)-1.+1.))/dx) ! Analytical solution for it+1 !
       endif   
      endif
      psi(ia) = 1.d0
    elseif (ifl_conf == 'WAVE1D') then  ! Sine-Wave configuration
      do i = imin-nbc, imax+nbc   
     !do i = imin, imax   ! Francis   
         psi(i) = exp(icpx*kx*(dx*float(i)-U*dt*(real(it)-1.+1.)))
      enddo
    endif

!    do i = imin-nbc, imax-nbc
!      phi(i,nm1) = phi(i,n)
!    enddo
    !*************************************************
    ! Exchange Ghost Cells
    !*************************************************   
!#ifdef NUMLAB_MPI
!     call numlab_MPI_exchange(ifl_obc,phi(:,nm1),imin,imax,nbc,nx)
!#endif
    !*************************************************  
    
    do i = imin, imax
      phi(i,np1)   = phi(i,n) + numlab_fadv (ifl_adv ,n,i,dt,dx,nx,imin,imax,nbc,U ,phi) &
                              + numlab_fdiff(ifl_diff,n,i,dt,dx,nx,imin,imax,nbc,Mx,phi)
    enddo

    !*************************************************
    ! Open boundary conditions
    !  & Exchange Ghost Cells
    !*************************************************
    call numlab_OBC(ifl_obc,relax_psi,phi(:,np1),psi,phi(:,n),np1,n,nm1,imin,imax,nbc,nx)
#ifdef NUMLAB_MPI
     call numlab_MPI_exchange(ifl_obc,phi(:,np1),imin,imax,nbc,nx)
#endif
    !*************************************************  

    !------------------------------------------------------------------------------
    ! ASCII Outputs of initial conditions (it=n=2)
    !------------------------------------------------------------------------------
    call numlab_output_ascii(10,np1)
endif

   !--------------------------------------------------------------------------
   ! Switch time-step
   !--------------------------------------------------------------------------
 
   nm1 = n 
   n   = np1
   np1 = nm1  

!******************************************************************************
! PART D: ASCII Outputs to check initializations (no format specified)
!******************************************************************************

! Only one process write output
if (mpirank == 0) then
    call numlab_output_ascii(2,-1)
endif
!------------------------------------------------------------------------------
! Lax-Wendroff scheme
!------------------------------------------------------------------------------
if ( ifl_diff == "LW") then
   ifl_diff = "H"
   Mx = U**2 * dt / 2.
endif 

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
      if (nbc == 0) then
       ia      = numlab_cyclic( int((real(nx)/2*dx+U*dt*(real(it)-1.+1.))/dx) , nx ) ! Analytical 
       psi(ia) = 1.d0
      else
       ia      = int((real(nx)/2*dx+U*dt*(real(it)-1.+1.))/dx) 
       if ( (ia >= imin-nbc).and.(ia <= imax+nbc) ) then
         psi(ia) = 1.d0
         else
         ia = min(max(i,imin-nbc),imax+nbc); ! So that ia can be erases at next time step.
       endif
      endif
   elseif (ifl_conf == 'WAVE1D') then  ! Sine-Wave configuration
      do i = imin-nbc, imax+nbc
         psi(i) = exp(icpx*kx*(dx*float(i)-U*dt*(real(it)-1.+1.)))
      enddo
   endif
   
    !--------------------------------------------------------------------------
    ! Space-Loop(s)
    !--------------------------------------------------------------------------
    
    do i = imin, imax   ! First stage

      if (ifl_time == 'FW' .or. (ifl_time == 'LF' .and. it == 1 )) then
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         ! Approximate solution (FW scheme):
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         phi(i,np1) = phi(i,n) + numlab_fadv (ifl_adv ,n,i,dt,dx,nx,imin,imax,nbc,U ,phi) &
                               + numlab_fdiff(ifl_diff,n,i,dt,dx,nx,imin,imax,nbc,Mx,phi)

      elseif (ifl_time == 'LF') then
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         ! Approximate solution (LF scheme):
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         phi(i,np1) = phi(i,nm1) + numlab_fadv (ifl_adv ,n,i,2.*dt,dx,nx,imin,imax,nbc,U ,phi) &
                                 + numlab_fdiff(ifl_diff,n,i,2.*dt,dx,nx,imin,imax,nbc,Mx,phi)

      elseif (ifl_time == 'RK3') then
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         ! Approximate solution (RK3 scheme, 1st stage): 
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         q1(i)      = numlab_fadv (ifl_adv ,n,i,dt,dx,nx,imin,imax,nbc,U ,phi) &
                    + numlab_fdiff(ifl_diff,n,i,dt,dx,nx,imin,imax,nbc,Mx,phi)
         phi(i,np1) = phi(i,n) + q1(i) / 3.

      endif
     enddo
   
    !*************************************************
    ! Open boundary conditions
    !  & Exchange Ghost Cells
    !*************************************************
    call numlab_OBC(ifl_obc,relax_psi,phi(:,np1),psi,phi(:,n),np1,n,nm1,imin,imax,nbc,nx)
#ifdef NUMLAB_MPI
    call numlab_MPI_exchange(ifl_obc,phi(:,np1),imin,imax,nbc,nx)
#endif
    !*************************************************
    
    if (ifl_time == 'LF') then
    
        do i = imin, imax
           phi(i,n  ) = phi(i,n  ) + gamma * ( phi(i,nm1) - 2. * phi(i,n) + phi(i,np1) )
        enddo
        
        !*************************************************
        ! Exchange Ghost Cells
        !*************************************************
#ifdef NUMLAB_MPI
        call numlab_MPI_exchange(ifl_obc,phi(:,n),imin,imax,nbc,nx)  
#endif
         !*************************************************      
        
    endif
    
   if (ifl_time == 'RK3') then
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Approximate solution (RK3 scheme, 2nd & 3rd stages): 
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   
    !*************************************************
    ! Exchange Ghost Cells
    !*************************************************
#ifdef NUMLAB_MPI
     call numlab_MPI_exchange(ifl_obc,q1(:),imin,imax,nbc,nx)
#endif
    !*************************************************

    do i = imin, imax  ! 2nd stage
        q2(i)      = numlab_fadv (ifl_adv ,np1,i,dt,dx,nx,imin,imax,nbc,U ,phi) &
                   + numlab_fdiff(ifl_diff,np1,i,dt,dx,nx,imin,imax,nbc,Mx,phi) &
                   - 5. * q1(i) / 9. 
    enddo

    do i = imin, imax  ! 2nd stage    
        phi(i,np1) = phi(i,np1) + 15. * q2(i) / 16. 
    enddo
      
    !*************************************************
    ! Open boundary conditions
    !  & Exchange Ghost Cells
    !*************************************************
    call numlab_OBC(ifl_obc,relax_psi,phi(:,np1),psi,phi(:,n),np1,n,nm1,imin,imax,nbc,nx)
#ifdef NUMLAB_MPI
    call numlab_MPI_exchange(ifl_obc,phi(:,np1),imin,imax,nbc,nx)
#endif
    !*************************************************

    do i = imin, imax ! 3rd stage
        q3(i)      = numlab_fadv (ifl_adv ,np1,i,dt,dx,nx,imin,imax,nbc,U ,phi) &
                    + numlab_fdiff(ifl_diff,np1,i,dt,dx,nx,imin,imax,nbc,Mx,phi) &
                    - 153. * q2(i) / 128.
    enddo
    
    !*************************************************
    ! Open boundary conditions
    !  & Exchange Ghost Cells
    !*************************************************
    call numlab_OBC(ifl_obc,relax_psi,q3(:),psi,phi(:,n),np1,n,nm1,imin,imax,nbc,nx)
#ifdef NUMLAB_MPI
     call numlab_MPI_exchange(ifl_obc,q3(:),imin,imax,nbc,nx)
#endif
    !*************************************************
    
    do i = imin, imax  ! 2nd stage
        phi(i,np1) = phi(i,np1) + 8. * q3(i) / 15.
    enddo

    !*************************************************
    ! Open boundary conditions
    !  & Exchange Ghost Cells
    !*************************************************
    call numlab_OBC(ifl_obc,relax_psi,phi(:,np1),psi,phi(:,n),np1,n,nm1,imin,imax,nbc,nx)
#ifdef NUMLAB_MPI
    call numlab_MPI_exchange(ifl_obc,phi(:,np1),imin,imax,nbc,nx)
#endif
    !*************************************************

    endif
  
!     !*************************************************
!     ! Exchange Ghost Cells
!     !*************************************************
! #ifdef NUMLAB_MPI
!      call numlab_MPI_exchange(ifl_obc,phi(:,np1),imin,imax,nbc,nx)
! #endif
!     !*************************************************
   
   !--------------------------------------------------------------------------
   ! ASCII outputs
   !--------------------------------------------------------------------------
   call numlab_output_ascii(10,np1)
   
   !--------------------------------------------------------------------------
   ! Netcdf time-step
   !--------------------------------------------------------------------------
#ifdef NUMLAB_NETCDF
   call numlab_output_netcdf(it)
#endif

   !--------------------------------------------------------------------------
   ! Switch time-step
   !--------------------------------------------------------------------------

   nm1 = n 
   n   = np1
   np1 = nm1  

enddo  ! End of Time Loop

!-------------------------------------------------------------------------
! Check phi summation over all domains
!-------------------------------------------------------------------------
    phi_sum = sum(phi(imin:imax,n))
#ifdef NUMLAB_MPI
        call MPI_REDUCE(phi_sum,phi_sum_mpi,1,MPI_DOUBLE_COMPLEX,MPI_SUM,0,MPI_COMM_WORLD,ierr)
        phi_sum=phi_sum_mpi
#endif

#ifdef NUMLAB_MPI
    if (mpirank == 0 ) then
#endif
   print *,"phi summation =", phi_sum
#ifdef NUMLAB_MPI
    endif
#endif
   
!--------------------------------------------------------------------------
! close ASCII output files
!--------------------------------------------------------------------------

close(10)
close(11)

#ifdef NUMLAB_NETCDF
!--------------------------------------------------------------------------
! close netcdf file
!--------------------------------------------------------------------------
call numlab_output_netcdf(-1)
#endif

#ifdef NUMLAB_MPI
call mpi_finalize(status)
#endif

!--------------------------------------------------------------------------
! Deallocate variables
!--------------------------------------------------------------------------

deallocate( phi )
deallocate( psi )
deallocate( q1 )
deallocate( q2 )
deallocate( q3 )
end program

