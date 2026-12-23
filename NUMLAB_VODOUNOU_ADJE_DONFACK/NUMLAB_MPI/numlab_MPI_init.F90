!******************************************************************************
!******************************************************************************
!
! NUMLAB : Partial Differential Equation (1D)
!                 NUMLAB_MPI
!
!
! Name(s):
! STUDENT1
! STUDENT2
!
!******************************************************************************
!
! - Initialization of the MPI parallel run.
!
!******************************************************************************
!******************************************************************************
subroutine numlab_MPI_init

use numlab_module_MPI
use numlab_module_variables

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

end subroutine numlab_MPI_init
