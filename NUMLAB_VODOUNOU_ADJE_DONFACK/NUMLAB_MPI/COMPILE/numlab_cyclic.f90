# 0 "numlab_cyclic.F90"
# 0 "<built-in>"
# 0 "<command-line>"
# 1 "/usr/include/stdc-predef.h" 1 3 4
# 0 "<command-line>" 2
# 1 "numlab_cyclic.F90"
!******************************************************************************
!******************************************************************************
!
! NUMLAB : Partial Differential Equation (1D)
! NUMLAB_MPI
!
!
! Name(s):
! STUDENT1
! STUDENT2
!
!******************************************************************************
!
! - Cyclic boundary conditions
!
!******************************************************************************
!******************************************************************************
function numlab_cyclic(i_n,nx_n)

use numlab_module_variables

implicit none

integer :: numlab_cyclic
integer :: i_n,nx_n


if (nbc == 0) then
    ! Configuration Open Boundary Conditions or MPI parallel run:
    numlab_cyclic = modulo(i_n-1,nx_n)+1
else
    ! Configuration SPIKE1D or WAVE1D without boundary conditions.
    numlab_cyclic = i_n
endif

return
end
