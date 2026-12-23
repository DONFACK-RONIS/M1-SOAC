# 0 "numlab_module_MPI.F90"
# 0 "<built-in>"
# 0 "<command-line>"
# 1 "/usr/include/stdc-predef.h" 1 3 4
# 0 "<command-line>" 2
# 1 "numlab_module_MPI.F90"
!******************************************************************************
!******************************************************************************
!
! NUMLAB : Partial Differential Equation (1D)
! NUMLAB_MPI
!
!
! ! SOLUTION FILE !
!
!******************************************************************************
!
! - MPI module
!
!******************************************************************************
!******************************************************************************

module numlab_module_MPI

!******************************************************************************
! NUMLAB MPI subroutines and functions (contained in this module)
!******************************************************************************

public :: numlab_MPI_init

!******************************************************************************
! MPI variables
!******************************************************************************

! Standart MPI variables:
include 'mpif.h'

integer :: neighbourRight, neighbourLeft
integer, dimension(MPI_STATUS_SIZE) :: status
integer :: send_request1, recv_request1
integer :: send_request2,recv_request2

contains

!******************************************************************************
!******************************************************************************
!
! NUMLAB : Partial Differential Equation (1D)
! NUMLAB_MPI
!
!******************************************************************************
!
! - Initialization of the MPI parallel run.
!
!******************************************************************************
!******************************************************************************
subroutine numlab_MPI_init

!use numlab_module_MPI
use numlab_module_variables
implicit none
# 84 "numlab_module_MPI.F90"
!******************************************************************************
! MPI communication if not lateral open boundary
! and not lateral cyclic boundary required
!
! ifl_OBC = "MPI" when MPI exchanges are required.
!******************************************************************************
if (imin == 1 .and. ifl_obc(1)/="CYC") then
    neighbourLeft = MPI_PROC_NULL
else
     ifl_obc(1) = "MPI"
endif
if (imax == nx .and. ifl_obc(2)/="CYC") then
    neighbourRight = MPI_PROC_NULL
else
     ifl_obc(2) = "MPI"
endif

! print *, mpirank,'--',neighbourLeft,neighbourRight,ifl_obc(1),'/',ifl_obc(2),imin,imax

end subroutine numlab_MPI_init


!******************************************************************************
!******************************************************************************
!
! NUMLAB : Partial Differential Equation (1D)
! NUMLAB_MPI
!
!******************************************************************************
!
! - Specification of the Open Boundary Conditions
! - OR specification or the MPI exchanges for a parallel run.
!
!******************************************************************************
!******************************************************************************

subroutine numlab_MPI_exchange(ifl_obc,tab,imin,imax,nbc,nx)

!#ifdef NUMLAB_MPI
! use numlab_module_MPI
!#endif
  implicit none
  integer,intent(in) :: imin,imax,nbc,nx
  double complex,intent(inout),dimension(imin-nbc:imax+nbc) :: tab
  integer :: j, ierr
  character*3,intent(inout) :: ifl_obc(1:2)
# 174 "numlab_module_MPI.F90"
end subroutine numlab_MPI_exchange


end module numlab_module_MPI
