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

function mat_cor=mat_cor(peq,sch)

 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % Computes gradient
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 iv=sch.iv;
 
 mat_cor=sparse(sch.nlt(iv),sch.nlt_tot);

 if iv==sch.u
  for l=1:sch.nl(1)
   
   is=sch.l2i(iv).i(l);
   js=sch.l2j(iv).j(l);
   ks=sch.l2k(iv).k(l);
   
   l_v     =sch.nlt(1)+sch.ijk2l(2).l(mod(is  -1,sch.nx(2))+1,mod(js  -1,sch.nx(2))+1,ks);
   l_im1   =sch.nlt(1)+sch.ijk2l(2).l(mod(is-1-1,sch.nx(2))+1,mod(js  -1,sch.nx(2))+1,ks);
   l_jp1   =sch.nlt(1)+sch.ijk2l(2).l(mod(is  -1,sch.nx(2))+1,mod(js+1-1,sch.nx(2))+1,ks);
   l_im1jp1=sch.nlt(1)+sch.ijk2l(2).l(mod(is-1-1,sch.nx(2))+1,mod(js+1-1,sch.nx(2))+1,ks);
   
   mat_cor(l,l_v     )=mat_cor(l,l_v     )+0.25*sch.dtl(iv)*peq.f;
   mat_cor(l,l_im1   )=mat_cor(l,l_im1   )+0.25*sch.dtl(iv)*peq.f;
   mat_cor(l,l_jp1   )=mat_cor(l,l_jp1   )+0.25*sch.dtl(iv)*peq.f;
   mat_cor(l,l_im1jp1)=mat_cor(l,l_im1jp1)+0.25*sch.dtl(iv)*peq.f;
   
  end
 end
 
 if iv==sch.v
  for l=1:sch.nl(2);
      
   is=sch.l2i(iv).i(l);
   js=sch.l2j(iv).j(l);
   ks=sch.l2k(iv).k(l);
   
   l_u     =sch.ijk2l(1).l(mod(is  -1,sch.nx(1))+1,mod(js  -1,sch.nx(1))+1,ks);
   l_ip1   =sch.ijk2l(1).l(mod(is+1-1,sch.nx(1))+1,mod(js  -1,sch.nx(1))+1,ks);
   l_jm1   =sch.ijk2l(1).l(mod(is  -1,sch.nx(1))+1,mod(js-1-1,sch.nx(1))+1,ks);
   l_ip1jm1=sch.ijk2l(1).l(mod(is+1-1,sch.nx(1))+1,mod(js-1-1,sch.nx(1))+1,ks);
   
   mat_cor(l,l_u     )=mat_cor(l,l_u     )-0.25*sch.dtl(iv)*peq.f;
   mat_cor(l,l_ip1   )=mat_cor(l,l_ip1   )-0.25*sch.dtl(iv)*peq.f;
   mat_cor(l,l_jm1   )=mat_cor(l,l_jm1   )-0.25*sch.dtl(iv)*peq.f;
   mat_cor(l,l_ip1jm1)=mat_cor(l,l_ip1jm1)-0.25*sch.dtl(iv)*peq.f;
   
  end
 end
 
end