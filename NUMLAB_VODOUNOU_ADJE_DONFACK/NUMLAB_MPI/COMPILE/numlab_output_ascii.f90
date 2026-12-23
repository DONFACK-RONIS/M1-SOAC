# 0 "numlab_output_ascii.F90"
# 0 "<built-in>"
# 0 "<command-line>"
# 1 "/usr/include/stdc-predef.h" 1 3 4
# 0 "<command-line>" 2
# 1 "numlab_output_ascii.F90"
subroutine numlab_output_ascii(choice,it_n)

use numlab_module_variables

implicit none
integer :: choice,it_n

if (choice==0) then

    ! Construct files name with rank number, only one process (domain)
    ! can acces a file in the same time
    lunit1=10+mpirank
    lunit2=100+mpirank

    ! Open files & leave them open:
    fileout1='OUTPUT/numlab_psi.dat.00'
    fileout2='OUTPUT/numlab_phi.dat.00'

    ! Suffix file name with his rank number
    write(fileout1(24:24),'(I1)') mpirank
    write(fileout2(24:24),'(I1)') mpirank ! limitation : max domain number = 9

    if (mpisz == 1) then
        fileout1='OUTPUT/numlab_psi.dat.seq'
        fileout2='OUTPUT/numlab_phi.dat.seq'
    endif
endif

if (choice==1) then
    open(unit=lunit1,file='OUTPUT/numlab_id.dat')
        write(lunit1,*) dt
        write(lunit1,*) nt
        write(lunit1,*) dx
        write(lunit1,*) imax-imin+1
        write(lunit1,*) ifl_conf
        write(lunit1,*) ifl_time
        write(lunit1,*) ifl_adv
        write(lunit1,*) ifl_diff
        write(lunit1,*) nbc
    close(lunit1)
endif

if (choice==2) then
    write(6,*)
    write(6,*) '------------ NUM LAB --------------'
    write(6,*) 'ifl_conf   = ',ifl_conf
    write(6,*) 'ifl_time   = ',ifl_time
    write(6,*) 'ifl_adv    = ',ifl_adv
    write(6,*) 'ifl_diff   = ',ifl_diff
    write(6,'(A,A3)') ' ifl_obc(1)  = ',ifl_obc(1)
    write(6,'(A,A3)') ' ifl_obc(2)  = ',ifl_obc(2)
    write(6,*) 'relax_psi(1:2)  =',relax_psi
    write(6,*)
    write(6,*) 'dt         = ',dt
    write(6,*) 'nt         = ',nt
    write(6,*) 'dx         = ',dx
    write(6,*) 'nx         = ',nx
    write(6,*) 'nbc        = ',nbc
    write(6,*) 'imin       = ',imin
    write(6,*) 'imax       = ',imax
    write(6,*)
    write(6,*) 'gamma      = ',gamma
    write(6,*) 'kx         = ',kx
    write(6,*) 'kx/pi*dx   = ',kx/pi*dx
    write(6,*)
    write(6,*) 'U          = ',U
    write(6,*) 'Mx         = ',Mx
    write(6,*)
    write(6,*) 'Courant Numbers'
    write(6,*) '   Advection  : ',U*dt/dx
    write(6,*) '   Diffusion  : ',Mx*dt/dx**2
    write(6,*) '------------ NUM LAB --------------'
    write(6,*)
endif


if (choice==10) then
   do i = imin-nbc,imax+nbc
      write(lunit1,*) real(psi(i)),imag(psi(i))
      write(lunit2,*) real(phi(i,it_n)),imag(phi(i,it_n))
   enddo
endif

return
end
