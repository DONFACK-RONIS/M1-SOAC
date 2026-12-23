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

function mat_grad=mat_grad(peq,sch)

 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % Computes gradient
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 iv=sch.iv;
 
 mat_grad=sparse(sch.nlt(iv),sch.nlt_tot);

 if iv==sch.u
  for l=1:sch.nl(1)
   
   is=sch.l2i(iv).i(l);
   js=sch.l2j(iv).j(l);
   ks=sch.l2k(iv).k(l);
   
   l_im1=sch.nlt(1)+sch.nlt(2)+sch.ijk2l(sch.press).l(mod(is-1-1,sch.nx(sch.press))+1,mod(js  -1,sch.ny(sch.press))+1,ks);
   l_p  =sch.nlt(1)+sch.nlt(2)+sch.ijk2l(sch.press).l(mod(is  -1,sch.nx(sch.press))+1,mod(js  -1,sch.ny(sch.press))+1,ks);
   
   mat_grad(l,l_p  )=mat_grad(l,l_p  )-peq.g*sch.dtl(iv)/sch.dx*sch.Hu(l);
   mat_grad(l,l_im1)=mat_grad(l,l_im1)+peq.g*sch.dtl(iv)/sch.dx*sch.Hu(l);
   %mat_grad(l,l_p  )=mat_grad(l,l_p  )-peq.H*peq.g*sch.dtl(iv)/sch.dx;
   %mat_grad(l,l_im1)=mat_grad(l,l_im1)+peq.H*peq.g*sch.dtl(iv)/sch.dx;
   
  end
 end
 
 if iv==sch.v
  for l=1:sch.nl(2);
      
   is=sch.l2i(iv).i(l);
   js=sch.l2j(iv).j(l);
   ks=sch.l2k(iv).k(l);
   
   l_jm1=sch.nlt(1)+sch.nlt(2)+sch.ijk2l(sch.press).l(mod(is  -1,sch.nx(sch.press))+1,mod(js-1-1,sch.ny(sch.press))+1,ks);
   l_p  =sch.nlt(1)+sch.nlt(2)+sch.ijk2l(sch.press).l(mod(is  -1,sch.nx(sch.press))+1,mod(js  -1,sch.ny(sch.press))+1,ks);
   
   mat_grad(l,l_p  )=mat_grad(l,l_p  )-peq.g*sch.dtl(iv)/sch.dy*sch.Hv(l);
   mat_grad(l,l_jm1)=mat_grad(l,l_jm1)+peq.g*sch.dtl(iv)/sch.dy*sch.Hv(l);
   %mat_grad(l,l_p  )=mat_grad(l,l_p  )-peq.H*peq.g*sch.dtl(iv)/sch.dy;
   %mat_grad(l,l_jm1)=mat_grad(l,l_jm1)+peq.H*peq.g*sch.dtl(iv)/sch.dy;
   
  end
 end
 
end