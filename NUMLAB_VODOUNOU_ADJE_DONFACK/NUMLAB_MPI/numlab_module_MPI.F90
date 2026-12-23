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
! - MPI module
!
!******************************************************************************
!******************************************************************************

module numlab_module_MPI

!******************************************************************************
!     NUMLAB MPI subroutines and functions (contained in this module)
!******************************************************************************

public :: numlab_MPI_init

!******************************************************************************
!     MPI variables
!******************************************************************************

! Standart MPI variables:
include 'mpif.h' 

integer                                              :: neighbourRight, neighbourLeft
integer, dimension(MPI_STATUS_SIZE)                  :: status
integer                                              :: send_request1, recv_request1
integer                                              :: send_request2,recv_request2

contains

!******************************************************************************
!******************************************************************************
!
! NUMLAB : Partial Differential Equation (1D)
!                 NUMLAB_MPI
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

#ifdef NUMLAB_MPI
call MPI_INIT (ierr)
! Get number of domain the parallel run
call MPI_COMM_SIZE ( MPI_COMM_WORLD ,mpisz,ierr) 
! Get my rank in the parallel universe
call MPI_COMM_RANK ( MPI_COMM_WORLD ,mpirank,ierr)

! Before allocating array we need to know 
! size of te domain ( local array size)
imax = nx/mpisz
imin = 1 + imax*mpirank
imax = imax + imin -1

if (mpirank+1 == mpisz) imax=imax+mod(nx,mpisz) 

! Calculate neighbour for parallel exchange
neighbourLeft=mpirank-1
neighbourRight=mpirank+1
! deals with cyclic conditions
if (mpirank == 0) then
    neighbourLeft = mpisz-1
endif
if (mpirank == mpisz-1) then
    neighbourRight = 0
endif
#endif

!******************************************************************************
! MPI communication if not lateral open boundary 
!  and not lateral cyclic boundary required
!
! ifl_OBC = "MPI" when MPI exchanges are required.
!******************************************************************************
if (imin ==  1 .and. ifl_obc(1)/="CYC") then
    neighbourLeft  = MPI_PROC_NULL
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
!                 NUMLAB_MPI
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
!  use numlab_module_MPI
!#endif
  implicit none
  integer,intent(in) :: imin,imax,nbc,nx
  double complex,intent(inout),dimension(imin-nbc:imax+nbc)   :: tab
  integer :: j, ierr
  character*3,intent(inout) :: ifl_obc(1:2)
  
#ifdef NUMLAB_MPI

!******************************************************************************
! MPI communication if not lateral open boundary 
!  and not lateral cyclic boundary required
!******************************************************************************

if ( ifl_obc(1) /= "MPI" ) then
    neighbourLeft  = MPI_PROC_NULL
endif
if ( ifl_obc(2) /= "MPI" ) then
    neighbourRight = MPI_PROC_NULL
endif
 
!******************************************************************************
! ! MPI communication to specify Open Boundary Conditions
!******************************************************************************

if (neighbourLeft /= MPI_PROC_NULL) then
    !send tab(imin:imin+nbc) to left neightbour
    call MPI_ISEND(tab(imin:imin+nbc ),nbc,MPI_DOUBLE_COMPLEX,neighbourLeft,10,MPI_COMM_WORLD,send_request1,ierr)
    !receive in tab(imin-2:imi-1) from left neightbour
    call MPI_IRECV(tab(imin-2:imin-1 ),nbc,MPI_DOUBLE_COMPLEX,neighbourLeft,11,MPI_COMM_WORLD,recv_request1,ierr)
endif
! send/recv Right
if (neighbourRight /= MPI_PROC_NULL) then
    !send tab(imax-1:imax) to right neightbour
    call MPI_ISEND(tab(imax-1:imax ),nbc,MPI_DOUBLE_COMPLEX,neighbourRight,11,MPI_COMM_WORLD,send_request2,ierr)
    !receive (imax+1:imax+2) rom right neightbour
    call MPI_IRECV(tab(imax+1:imax+2),nbc,MPI_DOUBLE_COMPLEX,neighbourRight,10,MPI_COMM_WORLD,recv_request2 ,ierr)
endif

! wait communication end
if (neighbourLeft /= MPI_PROC_NULL) then
    call MPI_Wait(send_request1,status,ierr)
    call MPI_Wait(recv_request1,status,ierr)
endif
if (neighbourRight /= MPI_PROC_NULL) then
    call MPI_Wait(send_request2,status,ierr)
    call MPI_Wait(recv_request2,status,ierr)
endif

#endif  
end subroutine numlab_MPI_exchange


end module numlab_module_MPI
