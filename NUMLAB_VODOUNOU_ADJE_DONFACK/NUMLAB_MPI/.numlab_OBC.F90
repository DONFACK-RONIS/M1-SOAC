!******************************************************************************
!******************************************************************************
!
! NUMLAB : Partial Differential Equation (1D)
!                 NUMLAB_MPI
!
!******************************************************************************
!
! - Specification of the Open Boundary Conditions
!
!******************************************************************************
!******************************************************************************

subroutine numlab_OBC(ifl_obc,relax_psi,tab,psi,phin,np1,n,nm1,imin,imax,nbc,nx)
! psi devient soltution OBC 
! tab  un seul pas de temps
! 

!#ifdef NUMLAB_MPI
!  use numlab_module_MPI
!#endif
  !use numlab_module_variables
  implicit none 
  
  character*3,intent(in)      :: ifl_obc(1:2)
  integer,intent(in)          :: imin,imax,np1,n,nm1,nbc,nx
  double complex,intent(inout),dimension(imin-nbc:imax+nbc) :: tab
  double complex,intent(in),dimension(imin-nbc:imax+nbc)        :: psi
  double complex,intent(in),dimension(imin-nbc:imax+nbc)        :: phin
  double precision            :: dft,dfx,dfx2,prod
  integer                     :: j
  double precision,intent(in) :: relax_psi(1:2)
  
  double precision :: tau_in=0.D0,tau_out=0.D0
  double precision :: tau
  
!******************************************************************************
!******************************************************************************
! Open Boundary Conditions: explicit specification
!******************************************************************************
!******************************************************************************
  
!******************************************************************************
! Relaxation parameter:
!******************************************************************************
tau_in  = relax_psi(1)
tau_out = relax_psi(2)

!******************************************************************************
! Western boundary
!******************************************************************************

select case (ifl_obc(1))

case ("CYC")
! Cyclic Boundaries:
    do j=1,nbc
        tab(imin-j)=tab(imax-j+1)
    enddo

case ("NEU") 
! Neumann OBC: Zero-Gradients at Boundaries:
    do j=1,nbc
        !tab(imin-j)=tab(imin-j+1) + tab(imin-j)-tab(imin-j+1)
        tab(imin-j)=tab(imin-j+1) + psi(imin-j)-psi(imin-j+1)
    enddo
    
case ("DIR")
! Dirichlet OBC: psi at Boundaries:
    do j=1,nbc
        !tab(imin-j)=0.
        tab(imin-j)=psi(imin-j)
    enddo

case ("RAD")
! Radiation (Orlansky-like) boundary conditions:
   do j=1,nbc
        dft=phin(imin-j+1)  -tab(imin-j+1)
        dfx=tab(imin-j+1)   -tab(imin+1-j+1)
        prod=dft*dfx
        dfx2=max(dfx*dfx,1.D-10)
        ! Test incoming (prod < 0) or outgoing (prod > 0) condition:
        if (prod < 0) then
            dft=0.D0
            tau=tau_in
        else
            tau=tau_out
        endif
        ! Compute value of boundary points:
        tab(imin-1-j+1)=(dfx2*phin(imin-1-j+1)+prod*tab(imin-j+1))/(dfx2+prod)
        ! Relaxe toward external solution:
        tab(imin-1-j+1)=(1.D0-tau)*tab(imin-1-j+1) + tau*psi(imin-1-j+1)
   enddo
   
end select
 
!******************************************************************************
! Eastern boundary
!******************************************************************************

select case (ifl_obc(2))

case ("CYC")
! Cyclic Boundaries:
    do j=1,nbc
        tab(imax+j)=tab(imin+j-1)
    enddo

case ("NEU") 
! Neumann OBC: Zero-Gradients at Boundaries:
    do j=1,nbc
        !tab(imax+j)=tab(imax+j-1) + tab(imax+j) - tab(imax+j-1)
        tab(imax+j)=tab(imax+j-1) + psi(imax+j) - psi(imax+j-1)
    enddo
    
case ("DIR")
! Dirichlet OBC: Zero at Boundaries:
    do j=1,nbc
        !tab(imax+j)=0.
        tab(imax+j)=psi(imax+j)
    enddo

case ("RAD")
! Radiation (Orlansky-like) boundary conditions:
   do j=1,nbc
        dft=phin(imax+j-1)  - tab(imax+j-1)
        dfx=tab(imax+j-1)   - tab(imax-1+j-1)
        prod=dft*dfx
        dfx2=max(dfx*dfx,1.D-10)
        ! Test incoming (prod < 0) or outgoing (prod > 0) condition:
        if (prod < 0.) then
            dft=0.D0
            tau=tau_in
        else
            tau=tau_out
        endif
        ! Compute value of boundary points:
        tab(imax+1+j-1)=(dfx2*phin(imax+1+j-1)+prod*tab(imax+j-1))/(dfx2+prod)
        ! Relax toward external solution:
        tab(imax+1+j-1)=(1.D0-tau)*tab(imax+1+j-1) + tau*psi(imax+1+j-1)
    enddo
end select
  
end subroutine numlab_OBC
