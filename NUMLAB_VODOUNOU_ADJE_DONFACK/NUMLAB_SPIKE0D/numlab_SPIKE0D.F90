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
double complex   :: q1        !
double complex   :: q2        !
double complex   :: q3
double complex   :: phi_1
double complex   :: phi_2
double precision :: gama
double complex   :: psi(0:nt)  ! solotion analytique
double complex   :: phi(0:nt)  ! solotion approchée
double complex   :: numlab_f      ! Function computing analytical function
double complex   :: alpha     ! a in the Ordinary Differential Equation
integer          :: it
character*4      :: iflag_time     ! choix du schema.
character*3      :: ifl_name     ! String with 3 characters.


!******************************************************************************
! PART C: Initializations
!******************************************************************************
alpha        =(0.D0,0.1D0)
psi(0)       =(1.D0,0.D0)
phi(0)       =(1.D0,0.D0)
dt           =1.D0
it           = 0                  ! it       = 0 
gama         = 0.1
ifl_name     = "Hi!"
iflag_time   = 'FW'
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
write(6,*)'Entre le type de schema numerique'
write(6,*)'FW: Euleur explicite ; LF: Leap-Frog ; BW: Euleur implicite;     TP: Trapèzoida ; RK3: Runge Kunta dordre 3'
read(5,*) iflag_time
if (iflag_time == "FW") then
   do it=0,nt-1
      phi(it+1)=(1+alpha*dt)*phi(it)
   enddo
elseif (iflag_time=="BW") then
   do it=0,nt-1
     phi(it+1)=phi(it)/(1-alpha*dt)
   enddo
elseif (iflag_time=="TP") then
   do it=0,nt-1
     phi(it+1)=(1+alpha*dt)*phi(it)
     phi(it+1)=phi(it)+alpha*dt/2*(phi(it+1)+phi(it))
   enddo
elseif (iflag_time=="LF") then
   phi(1)= (1+alpha*dt)*phi(0)
   do it=1,nt-1
     phi(it+1)=phi(it-1)+2*alpha*dt*phi(it)
     phi(it)=phi(it)+gama*(phi(it-1)-2*phi(it)+phi(it+1))
   enddo
elseif (iflag_time=="RK3") then
   do it=0,nt-1
      q1=alpha*dt*phi(it)
      phi_1=phi(it)+q1/3
      q2=alpha*dt*phi_1-5*q1/9
      phi_2=phi_1+15*q2/16
      q3=alpha*dt*phi_2-153*q2/128
      phi(it+1)=phi_2+8*q3/15
   enddo
endif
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
if (iflag_time=='FW') then
   open(unit=10,file='OUTPUT/numlab_phi_forward.dat')
elseif (iflag_time=='BW') then
   open(unit=10,file='OUTPUT/numlab_phi_backward.dat')
elseif (iflag_time=='LF') then
   open(unit=10,file='OUTPUT/numlab_phi_LF.dat')
elseif (iflag_time=='TP') then
   open(unit=10,file='OUTPUT/numlab_phi_TP.dat')
elseif (iflag_time=='RK3') then
   open(unit=10,file='OUTPUT/numlab_phi_RK3.dat')
endif
      ! Open file: specify the output unit (10)
                                                   !            and the name of the file
do it = 0 , nt                                 ! Beginning of the do loop
! écrire le temps et la solution analytique
   write(10,*) it,   real(phi(it)), aimag(phi(it)) !write in unit = 10
enddo
! end of do loop
close(10)                                          ! close unit = 10

write(6,*)
write(6,*) 'Output file saved'
write(6,*)

end 

