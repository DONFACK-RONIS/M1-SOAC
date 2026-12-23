%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%           Numerical Scheme ANALYZER                  %
%                                                      %
%                                    MATLAB Version    %
%                                                      %
%                             Written by F. Auclair    % 
%                                        LA/OMP/UPS    %
%                                     CROCO Project    %
% Web Documentation: see web.m file                    %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


 iv=1;
 for is=1:sch.nx(iv)
 for js=1:sch.ny(iv)
     
  l =sch.ijk2l(iv).l(is,js,ks);
  lhij    =sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is  -1,sch.nx(3))+1,mod(js  -1,sch.ny(3))+1,ks); %
  lhijm1  =sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is  -1,sch.nx(3))+1,mod(js-1-1,sch.ny(3))+1,ks); %
  lhijp1  =sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is  -1,sch.nx(3))+1,mod(js+1-1,sch.ny(3))+1,ks); %
  lhim1jp1=sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is-1-1,sch.nx(3))+1,mod(js+1-1,sch.ny(3))+1,ks); %
  lhim1j  =sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is-1-1,sch.nx(3))+1,mod(js  -1,sch.ny(3))+1,ks); %
  lhim1jm1=sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is-1-1,sch.nx(3))+1,mod(js-1-1,sch.ny(3))+1,ks); %
  
  y0(l            )=-0.25*peq.g/peq.f/sch.dy*(  y0(lhij    )-y0(lhijm1  )...
                                               +y0(lhijp1  )-y0(lhij    )...
                                               +y0(lhim1j  )-y0(lhim1jm1)...
                                               +y0(lhim1jp1)-y0(lhim1j  )...
                                              )*sch.Hu(l);                                        
  
  if sch.ntstp(3) == 2
   y0(sch.nl(1)+l)=y0(l);
  end
 end
 end
 
 iv=2;
 for is=1:sch.nx(iv)
 for js=1:sch.ny(iv)
     
  l =sch.ijk2l(iv).l(is,js,ks);

  lhij    =sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is  -1,sch.nx(3))+1,mod(js  -1,sch.ny(3))+1,ks); %
  lhim1j  =sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is-1-1,sch.nx(3))+1,mod(js  -1,sch.ny(3))+1,ks); %
  lhip1jm1=sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is+1-1,sch.nx(3))+1,mod(js-1-1,sch.ny(3))+1,ks); %
  lhijm1  =sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is  -1,sch.nx(3))+1,mod(js-1-1,sch.ny(3))+1,ks); %
  lhim1jm1=sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is-1-1,sch.nx(3))+1,mod(js-1-1,sch.ny(3))+1,ks); %
  lhip1j  =sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is+1-1,sch.nx(3))+1,mod(js  -1,sch.ny(3))+1,ks); %
  
                                          
  y0(sch.nlt(1)+l)= 0.25*peq.g/peq.f/sch.dx*(   y0(lhip1j  )-y0(lhij    )...
                                               +y0(lhip1jm1)-y0(lhijm1  )...
                                               +y0(lhijm1  )-y0(lhim1jm1)...
                                               +y0(lhij    )-y0(lhim1j  )...
                                              )*sch.Hv(l);
  
  if sch.ntstp(3) == 2
   y0(sch.nlt(1)+sch.nl(2)+l)=y0(sch.nlt(1)+l);
  end
 end
 end
 