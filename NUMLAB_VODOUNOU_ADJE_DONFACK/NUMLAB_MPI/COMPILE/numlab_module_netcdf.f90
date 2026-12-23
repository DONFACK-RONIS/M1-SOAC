# 0 "numlab_module_netcdf.F90"
# 0 "<built-in>"
# 0 "<command-line>"
# 1 "/usr/include/stdc-predef.h" 1 3 4
# 0 "<command-line>" 2
# 1 "numlab_module_netcdf.F90"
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
! - Netcdf module
!
!******************************************************************************
!******************************************************************************

module numlab_module_netcdf


use pnetcdf

!******************************************************************************
! NUMLAB Netcdf subroutines and functions (contained in this module).
!******************************************************************************

public :: numlab_output_netcdf
public :: handle_err

!******************************************************************************
! NUMLAB Netcdf variables.
!******************************************************************************

integer :: info
integer :: cmode
character(len=128) :: filename
integer,dimension(3) :: tdim
integer :: gridx_id, nx_id
integer :: psii_id, psir_id
integer :: phii_id, phir_id
integer :: time_id, timev_id
integer,save :: ncid

contains

!******************************************************************************
!
! - NETCDF outputs subroutine
! call numlab_output_netcdf(1) -> create file, netcdf header
! call numlab_output_netcdf(2) -> store data each time step
! call numlab_output_netcdf(-1) -> close file
!******************************************************************************
!******************************************************************************
!******************************************************************************

subroutine numlab_output_netcdf(icall)
# 232 "numlab_module_netcdf.F90"
end subroutine numlab_output_netcdf

!******************************************************************************
!
! - netcdf error decoder!
!******************************************************************************
!******************************************************************************
!******************************************************************************
subroutine handle_err(statusNetcdf)
# 254 "numlab_module_netcdf.F90"
end subroutine handle_err

end module numlab_module_netcdf
