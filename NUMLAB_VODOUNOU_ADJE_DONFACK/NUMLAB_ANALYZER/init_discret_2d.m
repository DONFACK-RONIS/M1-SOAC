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



for iv=1:sch.nv
    
 sch.ijk2l(iv).l=0;
 sch.xy(iv).x=0;
 sch.xy(iv).y=0;
 
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % Time step
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 
 if strcmpi(sch.type(iv).time,'LF')
   sch.dtl(iv)=2*sch.dt;
 else   
   sch.dtl(iv)=  sch.dt;
 end

 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % Size of state vector
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 
 sch.nl (iv)=sch.nx(iv)*sch.ny(iv);
 sch.nlt(iv)=sch.nl(iv)*sch.ntstp(iv);
 sch.nlt_tot=sch.nlt_tot+sch.nlt(iv);

 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % (i,j,k) <--> l conversion matrices
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 
 l=0;
 ks=1;
 for is=1:sch.nx(iv)
 for js=1:sch.ny(iv)
   l=l+1;  
   sch.l2i  (iv).i(l)=is;  
   sch.l2j  (iv).j(l)=js;  
   sch.l2k  (iv).k(l)=ks;  
   sch.ijk2l(iv).l(is,js,ks)=l;
   sch.xy   (iv).x(is,js)=(is-1)*sch.dx;
   sch.xy   (iv).y(is,js)=(js-1)*sch.dy;
 end
 end

 sch.nl (iv)=sch.nx(iv)*sch.ny(iv);
 sch.nlt(iv)=sch.nl(iv)*sch.ntstp(iv);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% CFL
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
sch.cflu=peq.U*sch.dtl(1)/sch.dx;
