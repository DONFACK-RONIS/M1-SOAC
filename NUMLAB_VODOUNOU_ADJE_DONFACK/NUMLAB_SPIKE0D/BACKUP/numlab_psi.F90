!******************************************************************************
!******************************************************************************
!
!            NUMLAB: example File
!
!
! Name(s):
! STUDENT1
! STUDENT2
!
!******************************************************************************
!
!  - This is a "example" file, read-it carefully. It contains "most" of 
!    the Fortran commands you need during your Numerical Laboratory (NUMLAB).
!  - Compile this program in GFortran using : 
!        gfortran numlab_example.F90 -o numlab_example.exe
!  - Run this program:
!        numlab_example.exe
!
!******************************************************************************
!******************************************************************************

program numlab

implicit none    ! No Implicit variables: all Fortran variables should be defined

!******************************************************************************
! PART A: Definition ==> Integer parameter
!******************************************************************************
integer, parameter :: nt = 100    ! Number of time steps:

!******************************************************************************
! PART B: Definitions ==> Variables...
!******************************************************************************

!real             :: var0          ! simple precision real variable
double precision :: dt         ! pas de temps
double complex   :: psi(0:nt)  ! var2 is a double precision complex
double complex   :: numlab_f      ! Function computing analytical function
double complex   :: alpha     ! a in the Ordinary Differential Equation
integer          :: it
character*3      :: ifl_name      ! String with 3 characters.


!******************************************************************************
! PART C: Initializations
!******************************************************************************
alpha        =(-0.1D0,0.D0)
psi(0)       =(1.D0,0.D0)
dt           =1.D0
it           = 0                  ! it       = 0 
ifl_name     = "Hi!"

!******************************************************************************
! PART D: ASCII Outputs to check initializations (no format specified)
!******************************************************************************
write(6,*)
write(6,*) '------------ NUM_LAB_1 --------------'
write(6,*) 'ifl_name = ',ifl_name
write(6,*) 'it   = ',it
write(6,*) 'alpha  = ',alpha
write(6,*) 'psi(0) = ',psi(0)
write(6,*) 'nt     = ',nt

write(6,*) '------------ NUM_LAB_1 --------------'
write(6,*)


!******************************************************************************
! PART E: Computation
!******************************************************************************

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     (i) Fortran DO LOOP: starting with first element it = 0 
!                multiply var2(it) by 4.5, 
!                add its imaginary part and twice its real part
!                and divide this by the sum of its absolute valute and (it+1)
!                put the result in var2(it+1)
!                stop after computing var2(par1-1)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! solution analytique
do it=1,nt
   psi(it)=psi(0)*exp(alpha*it*dt)
enddo

!******************************************************************************
! PART F: ASCII Outputs in a file:
!******************************************************************************

open(unit=10,file='OUTPUT/numlab_psi.dat')        ! Open file: specify the output unit (10)
                                                   !            and the name of the file
do it = 0 , nt                                 ! Beginning of the do loop
! écrire le temps et la solution analytique
   write(10,*) it, real(psi(it)), aimag(psi(it))! write in unit = 10
enddo
! end of do loop
close(10)                                          ! close unit = 10

write(6,*)
write(6,*) 'Output file saved'
write(6,*)

end 

