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

program program_name

implicit none    ! No Implicit variables: all Fortran variables should be defined

!******************************************************************************
! PART A: Definition ==> Integer parameter
!******************************************************************************
integer, parameter :: par1 = 10    ! Declare & Affecte a value (3) to the integer 
                                   ! parameter par1

!******************************************************************************
! PART B: Definitions ==> Variables...
!******************************************************************************

real             :: var0          ! simple precision real variable
double precision :: var1          ! double precision real variable
double complex   :: var2(0:par1)  ! var2 is a double precision complex 
                                  ! array with par1 elements
double complex   :: numlab_f      ! Function computing analytical function
integer          :: iv,it
character*3      :: ifl_name      ! String with 3 characters.


!******************************************************************************
! PART C: Initializations
!******************************************************************************
var0         = 1.E-1              ! var0     = 0.1
var1         = 2.5D1              ! var1     = 2.5*10^1 = 25.
var2(0)      = (3.D0,1.1D0)       ! var2(0)  = 3. + 1.1*i
var2(1:par1) = (0.  ,2.5D0)       ! var2(1:) = 0. + 2.5*i
iv           = 1                  ! iv       = 1           ! No dot for integer value
it           = 0                  ! it       = 0 
ifl_name     = "Hi!"

!******************************************************************************
! PART D: ASCII Outputs to check initializations (no format specified)
!******************************************************************************
write(6,*)
write(6,*) '------------ NUM_LAB_1 --------------'
write(6,*) 'ifl_name = ',ifl_name
print    *,'var0 = ',var0 
print    *,'var1 = ',var1 
write(*,*) 'var2 = ',var2(1:2)
write(*,*) 'iv   = ',iv
write(6,*) 'it   = ',it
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

do it = 1,par1-1                                        ! Beginning of do loop running from 1 to par1-1 
   var2(it+1) = real(it+2)                              ! Computes var2
enddo                                                   ! end of do loop
if (ifl_name == "Hi!") then                             ! Condition branching... 
   do it = par1-1,1,-2                                  ! Beginning of do loop running from par1-1 to 1 
      var2(it+1) = var2(it) + numlab_f(it,par1,var2)    ! Computes var2
   enddo                                                ! end of do loop
endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     (ii) call a subroutine 
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

call numlab_sub(var1)

write(6,*) 'New value of var1 = ', var1

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     (iii) if iv is equal to 1 divide   complex array var2 by 1000.
!           if iv is equal to 2 multiply complex array var2 by 1000.
!           if iv is equal to anyother value multiply complex array var 2 by 10.
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

if     ( iv == 1 ) then
   var2 = var2 / 1.d3
elseif ( iv == 2 ) then
   var2 = var2 * 1.d3
else
   var2 = var2 / 1.d1
endif

! Example of indice out of bound (should be it=0):
it = 0
var2(it) = 7.d0

!******************************************************************************
! PART F: ASCII Outputs in a file:
!******************************************************************************

open(unit=10,file='OUTPUT/output_file.dat')        ! Open file: specify the output unit (10) 
                                                   !            and the name of the file
do it = 1 , par1                                   ! Beginning of the do loop
   write(10,*) real(var2(it)),imag(var2(it))       ! write in unit = 10 
enddo                                              ! end of do loop
close(10)                                          ! close unit = 10

write(6,*)
write(6,*) 'Output file saved'
write(6,*)

end 

!******************************************************************************
! PART G: definition of the procedures & functions
!******************************************************************************

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Subroutine: 
! Input: 
!        var1 (double precision) 
!
! Output:
!        var1 (double precision) 
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine numlab_sub(var)

implicit none                ! Every variable must be defined to compile.

double precision :: var 
integer          :: ii


! Computes the new value of var: 2 * var + 1
ii  = 1
var = var *  2. + real(ii) 


return

end subroutine numlab_sub
 
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! To compute a particular analytical function:
! Input: 
!        it   (integer)        : time index
!        var2 (double complex) : double complex parameter 
!
! Output:
!        numlab_f (double complex): analytical function...
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

function numlab_f (it,par1,var2)

implicit none                ! Every variable must be defined to compile.

integer        :: it,par1      ! Integer input parameters
double complex :: var2(0:par1) ! double complex input parameter
double complex :: numlab_f     ! Function is "double complex"


! Computes analytical function for "time indice" it knowing var2:
numlab_f = ( var2(it) * 4.5  + imag(var2(it)) + 2. * real(var2(it)) ) &   ! 2-line F90 command  :  
              / ( abs (var2(it)) + real(it+1))                            ! 1st line ends with &

return

end function numlab_f
