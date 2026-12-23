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
! - Numlab variables module
!
!******************************************************************************
!******************************************************************************
module numlab_module_variables 

integer,parameter :: nt=100,nx=30
integer                                              :: mpisz=1, mpirank=0
integer                                              :: ierr,lunit1,lunit2
double precision                                     :: dt,U,dx,gamma,kx,pi,Mx
double complex                                       :: fadv,icpx
integer                                              :: it,i,ia,n,nm1,np1,it_beg
integer                                              :: imin=1, imax=nx
double complex,allocatable,dimension(:,:)            :: phi
double complex,allocatable,dimension(:)              :: q1, q2, q3, psi
character * 3                                        :: ifl_time,ifl_adv,ifl_diff
character * 3                                        :: ifl_obc(1:2)
character * 10                                       :: ifl_conf
integer                                              :: nbc
character(len=30)                                    :: fileout1, fileout2
double precision                                     :: relax_psi(1:2)

end module numlab_module_variables
