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



 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % Bathy on mass points
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 iv=3;
 ks=1;
 sch.hgauss=2*sch.dx;
 
 i0=floor(sch.nx(iv)/2);
 j0=floor(sch.ny(iv)/2);
 
 for l=1:sch.nl(iv)
     
  is=sch.l2i(iv).i(l);
  js=sch.l2j(iv).j(l);
  
  if strcmpi(sch.conf,'geostrophy2')
   sch.Hp(l)=peq.H*(1-0.25*sin(2*pi*(js-1)/sch.ny(3))*(1-0.25*sin(2*pi*(is-1)/sch.nx(3)))); 
  elseif strcmpi(sch.conf,'wind')
   dist=sqrt((is-i0)^2*sch.dx^2+(js-j0)^2*sch.dy^2);
   sch.Hp(l)=peq.H*(1-0.1*exp(-dist^8/sch.hgauss^8));
  else
   sch.Hp(l)=peq.H;
  end

  sch.Hpij (is,js)=sch.Hp(l);
  sch.bathy(is,js)=sch.Hp(l);
 end

 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % Bathy on other points
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 for l=1:sch.nl(iv)
     
  is=sch.l2i(iv).i(l);
  js=sch.l2j(iv).j(l);
  
  luij  =sch.ijk2l(1).l(mod(is  -1,sch.nx(3))+1,mod(js  -1,sch.ny(3))+1,ks);
  lip1j =sch.ijk2l(3).l(mod(is  -1,sch.nx(3))+1,mod(js  -1,sch.ny(3))+1,ks);
  
  lvij  =sch.ijk2l(2).l(mod(is+1-1,sch.nx(3))+1,mod(js  -1,sch.ny(3))+1,ks);
  lijp1 =sch.ijk2l(3).l(mod(is  -1,sch.nx(3))+1,mod(js+1-1,sch.ny(3))+1,ks);
  
  sch.Hu(luij)=0.5*(sch.Hp(l)+sch.Hp(lip1j));
  sch.Hv(lvij)=0.5*(sch.Hp(l)+sch.Hp(lijp1));
  
 end
 
 sch.Hy=[sch.Hu';sch.Hv';sch.Hp'];
 
 if sch.ntstp(1) == 2 & sch.ntstp(2) == 2 & sch.ntstp(3) == 2
    sch.Hy=[sch.Hu';sch.Hu';sch.Hv';sch.Hv';sch.Hp';sch.Hp'];
 elseif sch.ntstp(1)*sch.ntstp(2)*sch.ntstp(3)>3
    'Error Time Stepping!'
 end
