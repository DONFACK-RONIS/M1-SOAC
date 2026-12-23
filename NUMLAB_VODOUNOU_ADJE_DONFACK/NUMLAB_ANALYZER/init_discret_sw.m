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
 % Position of state-vector variables
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 
 sch.press=3;
 sch.u=1;
 sch.v=2;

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
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% (i,j,k) <--> l conversion matrices
%         pour les variables auxiliaires
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

iv=4;

l=0;
ks=1;
sch.nx(iv)=sch.nx(3);
sch.ny(iv)=sch.ny(3);
sch.ntstp(iv)=sch.ntstp(3);

for is=1:sch.nx(iv)
for js=1:sch.ny(iv)
   l=l+1;  
   sch.l2i  (iv).i(l)=is;  
   sch.l2j  (iv).j(l)=js;  
   sch.l2k  (iv).k(l)=ks;  
   sch.ijk2l(iv).l(is,js,ks)=l;
   sch.xy(iv).x(is,js)=(is-1)*sch.dx;
   sch.xy(iv).y(is,js)=(js-1)*sch.dy;
end
end

sch.nl (iv)=sch.nx(iv)*sch.ny(iv);
sch.nlt(iv)=sch.nl(iv)*sch.ntstp(iv);
sch.npress =sch.nlt(1)+sch.nlt(2);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Bathy field
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
bathy_sw

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% CFL
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
sch.cflu=peq.U*sch.dtl(1)/sch.dx;
sch.cflv=peq.V*sch.dtl(2)/sch.dy;
sch.cflc=sqrt(peq.g*peq.H)*sch.dtl(3)/sch.dx;
