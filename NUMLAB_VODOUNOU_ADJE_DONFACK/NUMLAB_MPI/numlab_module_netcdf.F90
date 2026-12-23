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
! - Netcdf module
!
!******************************************************************************
!******************************************************************************

module numlab_module_netcdf


use pnetcdf 

!******************************************************************************
!     NUMLAB Netcdf subroutines and functions (contained in this module).
!******************************************************************************

public :: numlab_output_netcdf
public :: handle_err

!******************************************************************************
!     NUMLAB Netcdf variables.
!******************************************************************************

integer                                              :: info
integer                                              :: cmode
character(len=128)                                   :: filename
integer,dimension(3)                                 :: tdim
integer                                              :: gridx_id, nx_id
integer                                              :: psii_id, psir_id
integer                                              :: phii_id, phir_id
integer                                              :: time_id, timev_id
integer,save                                         :: ncid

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

#ifdef NUMLAB_NETCDF
use pnetcdf

#ifdef NUMLAB_MPI
use numlab_module_MPI
#endif

!use numlab_module_netcdf
use numlab_module_variables

implicit none    ! No Implicit variables: all Fortran variables should be defined
! include 'mpif.h'

integer                       :: icall,iasciioutput=0
double precision              :: tmpR(  imin:imax ),  &
                                 tmpI(  imin:imax )
integer(KIND=MPI_OFFSET_KIND) ,dimension(2)          :: start, count
double precision,dimension(1)                        :: rtime
integer ,save                                        :: idx=0
    
integer                                              :: statusNetcdf

If (mpirank == 0 .and. iasciioutput == 1) write(6,*) 'NETCDF Outputs in Files: it = ',icall

if (icall == 1 ) then
!------------------------------------------------------------------------------
!----------------------1st Time-step-------------------------------------------
!------------------------------------------------------------------------------
      
      ! create ouput file  
      ! Next classic netcdf      
!       statusNetcdf = nf90_create(  path = "OUTPUT/numlab.nc",    &
!                                 cmode = NF90_CLASSIC_MODEL, ncid = ncid)
      call MPI_Info_create(info, statusNetcdf)
      filename = "OUTPUT/numlab.nc"
!       cmode = IOR(NF90_CLOBBER, NF90_64BIT_DATA)
      cmode = nf90_clobber
      statusNetcdf = nf90mpi_create(MPI_COMM_WORLD, filename, cmode, &
                               info, ncid)
      if (statusNetcdf /= nf90_NoErr) call handle_err(statusNetcdf)

      !----------------------------------------
      ! create and define header of ouput file
      !----------------------------------------
      ! create dimensions----------------------
      statusNetcdf = nf90mpi_def_dim(ncid, "nx", int(nx,kind=8), nx_id)
      if (statusNetcdf /= nf90_NoErr) call handle_err(statusNetcdf)
      statusNetcdf = nf90mpi_def_dim(ncid, "time", NF90MPI_UNLIMITED, time_id)
      if (statusNetcdf /= nf90_NoErr) call handle_err(statusNetcdf)
      ! Define the variables---------------------
      statusNetcdf = nf90mpi_def_var(ncid, "grid_x", NF90_DOUBLE, &
                            (/ nx_id /), gridx_id)
      if(statusNetcdf /= nf90_NoErr) call handle_err(statusNetcdf)
      statusNetcdf = nf90mpi_def_var(ncid, "time", NF90_DOUBLE, &
                            (/ time_id /), timev_id)
      if(statusNetcdf /= nf90_NoErr) call handle_err(statusNetcdf)
      
      
      !----------------------------------------
      ! CAUTION: Netcdf doesn't have COMPLEX number.
      ! Store real and imaginary parts
      !----------------------------------------

      ! Store psi:
      statusNetcdf = nf90mpi_def_var(ncid, "psir", NF90_DOUBLE, &
                            (/ nx_id, time_id /), psir_id)
      if(statusNetcdf /= nf90_NoErr) call handle_err(statusNetcdf)
      statusNetcdf = nf90mpi_put_att(ncid, psir_id, "long_name",  &
                            "Semi Analytical solution real part")
      if(statusNetcdf /= nf90_NoErr) call handle_err(statusNetcdf)
      statusNetcdf = nf90mpi_def_var(ncid, "psii", NF90_DOUBLE, &
                            (/ nx_id, time_id /), psii_id)
      if(statusNetcdf /= nf90_NoErr) call handle_err(statusNetcdf)
      statusNetcdf = nf90mpi_put_att(ncid, psii_id, "long_name", &
                        "Semi Analytical solution imaginary part") 
      if(statusNetcdf /= nf90_NoErr) call handle_err(statusNetcdf)
      
      ! Store phi_h:
      statusNetcdf = nf90mpi_def_var(ncid, "phir", NF90_DOUBLE, &
                            (/ nx_id, time_id /), phir_id)
      statusNetcdf = nf90mpi_put_att(ncid, phir_id, "long_name",  &
                            "Numerical solution real part")
      if(statusNetcdf /= nf90_NoErr) call handle_err(statusNetcdf)
      statusNetcdf = nf90mpi_def_var(ncid, "phii", NF90_DOUBLE, &
                            (/ nx_id, time_id /), phii_id)
      statusNetcdf = nf90mpi_put_att(ncid, phii_id, "long_name", &
                            "Numerical solution imaginary part") 
      if(statusNetcdf /= nf90_NoErr) call handle_err(statusNetcdf)
      

      ! close define mode----------------------------------
      statusNetcdf = nf90mpi_enddef(ncid)
      if (statusNetcdf /= nf90_NoErr) call handle_err(statusNetcdf)  
      
      ! write grid and bathy datas
      do i = imin, imax
        tmpR(i) = real(i-1)*dx
      enddo
      start = (/ imin          ,         idx /)
      count = (/ imax-imin+1   ,          1  /)   

      statusNetcdf = nf90mpi_put_var_all(ncid, gridx_id, tmpR, &
                                                start = start ,count = count)
      if(statusNetcdf /= nf90_NoErr) call handle_err(statusNetcdf)

    
endif        

if (icall >= 1 ) then
!------------------------------------------------------------------------------
!----------------------All Time-steps------------------------------------------
!------------------------------------------------------------------------------
   ! Write temporal data
   ! Time
   idx=idx+1
   start(1)=idx
   count(1) = 1
   rtime= real(it-1)*dt
   statusNetcdf = nf90mpi_put_var_all(ncid, timev_id, &
                rtime,start = start ,count = count)
   if(statusNetcdf /= nf90_NoErr) then
    print *,"time output :"
    call handle_err(statusNetcdf)
   endif
   
   start = (/ imin          ,          idx /)
   count = (/ imax-imin+1   ,           1  /)   
   !   writing     psir and psii_id
   do i = imin, imax
         !psi ----------------------------------------------
         tmpR(i) = real(psi  (i )) 
         tmpI(i) = imag(psi  (i  )) 
   enddo
   statusNetcdf = nf90mpi_put_var_all(ncid, psir_id, &
		tmpR,start = start ,count = count)
   if(statusNetcdf /= nf90_NoErr) then
    print *,"psir output :"
    call handle_err(statusNetcdf)
   endif
    statusNetcdf = nf90mpi_put_var_all(ncid, psii_id, &
	  tmpI,start = start ,count = count)
    if(statusNetcdf /= nf90_NoErr) then
       print *,"psii output"
       call handle_err(statusNetcdf)
    endif
   do i = imin, imax
      !phi_h ----------------------------------------------
      tmpR(i) = real(phi  (i,n  ))
      tmpI(i) = imag(phi  (i,n  ))
   enddo
   statusNetcdf = nf90mpi_put_var_all(ncid, phir_id, &
		tmpR,start = start ,count = count)
    if(statusNetcdf /= nf90_NoErr) then
        print *,"phir output:"
        call handle_err(statusNetcdf)
    endif
    statusNetcdf = nf90mpi_put_var_all(ncid, phii_id, &
		tmpI,start = start ,count = count)
    if(statusNetcdf /= nf90_NoErr) then 
        print *,"phii output:"
        call handle_err(statusNetcdf)
    endif  
endif


if (icall == -1 ) then
!------------------------------------------------------------------------------
!----------------------  Close file--------------------------------------------
!------------------------------------------------------------------------------
   statusNetcdf = nf90mpi_close(ncid)
   if (statusNetcdf /= nf90_NoErr) call handle_err(statusNetcdf)  
endif

#endif

end subroutine numlab_output_netcdf

!******************************************************************************
!
! - netcdf error decoder!
!******************************************************************************
!******************************************************************************
!******************************************************************************
subroutine handle_err(statusNetcdf)

#ifdef NUMLAB_NETCDF
  use mpi
  use pnetcdf
  
  integer , intent ( in) :: statusNetcdf
     
  if(statusNetcdf /= nf90_NoErr) then
     print *, trim(nf90mpi_strerror(statusNetcdf))
     stop "Stopped"
  end if
#endif

end subroutine handle_err

end module numlab_module_netcdf
