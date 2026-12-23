!******************************************************************************
!******************************************************************************
!
! NUMLAB_SPIKE1D : Partial Differential Equation (1D)
!
!
! Name(s):
! STUDENT1
! STUDENT2
!
!******************************************************************************
!
! - Test Cyclic Boundary Conditions 
!
!******************************************************************************
!******************************************************************************

program numlab_example

implicit none

!******************************************************************************
! PART B: Definitions ==> Variables
!******************************************************************************
integer :: nx
integer  :: is,itest

! Declare external (integer) function before calling it:
external :: numlab_cyclic
integer  :: numlab_cyclic


!******************************************************************************
! PART C: Initializations
!******************************************************************************
! Domaine size:
nx = 16

!******************************************************************************
! PART D: ASCII Outputs to check initializations (no format specified)
!******************************************************************************
write(6,*) 'nx = ',nx
write(6,*)

!******************************************************************************
! PART E: Computations
!******************************************************************************
! Initialize loop:
is = 0
     
do while (is .ne. -99)
! Indice to be tested:
write (6,*) 'Your Entry to be tested (-99 to exit):' 
read  (5,*) is 

! Cyclic boundary conditions: function to be tested:
itest = numlab_cyclic(is,nx)

! Display results:
write(6,*) 'is   = ',is
write(6,*) 'itest= ',itest
write(6,*) 

enddo

end 
