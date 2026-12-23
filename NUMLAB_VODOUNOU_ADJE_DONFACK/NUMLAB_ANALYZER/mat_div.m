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

function mat_div=mat_div(peq,sch)

 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % Computes gradient
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 iv=sch.iv;
 mat_div=sparse(sch.nlt(iv),sch.nlt_tot);

 for l=1:sch.nl(iv);
   is=sch.l2i(iv).i(l);
   js=sch.l2j(iv).j(l);
   ks=sch.l2k(iv).k(l);
   
   l_ip1=sch.ijk2l(sch.u).l(mod(is+1-1,sch.nx(sch.u))+1,mod(js  -1,sch.ny(sch.u))+1,ks);
   l_u  =sch.ijk2l(sch.u).l(mod(is  -1,sch.nx(sch.u))+1,mod(js  -1,sch.ny(sch.u))+1,ks);
   
   mat_div(l,l_ip1)=mat_div(l,l_ip1)-sch.dtl(iv)/sch.dx;
   mat_div(l,l_u  )=mat_div(l,l_u  )+sch.dtl(iv)/sch.dx;
   
   l_jp1=sch.nlt(1)+sch.ijk2l(sch.v).l(mod(is  -1,sch.ny(sch.v))+1,mod(js+1-1,sch.ny(sch.v))+1,ks);
   l_v  =sch.nlt(1)+sch.ijk2l(sch.v).l(mod(is  -1,sch.ny(sch.v))+1,mod(js  -1,sch.ny(sch.v))+1,ks);
   
   mat_div(l,l_jp1)=mat_div(l,l_jp1)-sch.dtl(iv)/sch.dy;
   mat_div(l,l_v  )=mat_div(l,l_v  )+sch.dtl(iv)/sch.dy;
 end
 
 
end