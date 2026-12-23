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


yvit=y./sch.Hy;
yd=md*y;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% u-velocity
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
iv=1;
for l=1:sch.nl(iv)
    
    is=sch.l2i(iv).i(l);
    js=sch.l2j(iv).j(l);
       
    l_ip1=sch.ijk2l(1).l(mod(is+1-1,sch.nx(1))+1,mod(js-1,sch.ny(1))+1,ks);
       
    yu (is,js)=0.5*(yvit(l)/sch.Hu(l)+yvit(l_ip1)/sch.Hu(l_ip1));
       
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% v-velocity
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
iv=2;
for l=1:sch.nl(iv)
    
    is=sch.l2i(iv).i(l);
    js=sch.l2j(iv).j(l);
       
    l_jp1=sch.ijk2l(2).l(mod(is-1,sch.ny(2))+1,mod(js+1-1,sch.ny(2))+1,ks);
       
    yv (is,js)=0.5*(yvit(sch.nlt(1)+l)/sch.Hv(l)+yvit(sch.nlt(1)+l_jp1)/sch.Hv(l_jp1));
       
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % h & div
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
iv=3;
for l=1:sch.nl(iv)
    
    is=sch.l2i(iv).i(l);
    js=sch.l2j(iv).j(l);
       
    l_ip1=sch.ijk2l(1).l(mod(is+1-1,sch.nx(1))+1,mod(js  -1,sch.ny(1))+1,ks);
    l_jp1=sch.ijk2l(2).l(mod(is  -1,sch.ny(2))+1,mod(js+1-1,sch.ny(2))+1,ks);
       
    yh (is,js)=y (sch.nlt(1)+sch.nlt(2)+l);
    ydp(is,js)=yd(sch.nlt(1)+sch.nlt(2)+l);
       
end