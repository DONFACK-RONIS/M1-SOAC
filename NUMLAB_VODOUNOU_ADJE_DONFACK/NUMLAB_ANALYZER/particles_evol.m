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

function part=particles_evol(npart,part,peq,sch,conf,y)

 for ipart=1:npart
 
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % Cyclic
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%     
 
   part(ipart).i=round(part(ipart).M(1)/sch.dx)+1;
   part(ipart).j=round(part(ipart).M(2)/sch.dy)+1;
   
   cir=0;
   if part(ipart).i > sch.nx(3)
      part(ipart).i=part(ipart).i-sch.nx(3);
      cir=cir+[-sch.nx(3)*sch.dx;0];
   end
   if part(ipart).i<1
      part(ipart).i=part(ipart).i+sch.nx(3);
      cir=cir+[+sch.nx(3)*sch.dx;0];
   end
   if part(ipart).j > sch.ny(3)
      part(ipart).j=part(ipart).j-sch.ny(3);
      cir=cir+[0;-sch.ny(3)*sch.dy];
   end
   if part(ipart).j<1
      part(ipart).j=part(ipart).j+sch.ny(3);
      cir=cir+[0;+sch.ny(3)*sch.dy];
   end
   
   part(ipart).M=part(ipart).M+cir;
   part(ipart).N=part(ipart).N+cir;
   part(ipart).P=part(ipart).P+cir;
   part(ipart).Q=part(ipart).Q+cir;
     
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % Translation
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%   
 
   lu=           sch.ijk2l(1).l(part(ipart).i,part(ipart).j,part(ipart).k);
   lv=sch.nlt(1)+sch.ijk2l(2).l(part(ipart).i,part(ipart).j,part(ipart).k);
   lp=           sch.ijk2l(3).l(part(ipart).i,part(ipart).j,part(ipart).k);
   lr=sch.nlt(3)+sch.ijk2l(4).l(part(ipart).i,part(ipart).j,part(ipart).k); 
 
   vtrans=[peq.U+y(lu) peq.V+y(lv)]';
   
   part(ipart).M=part(ipart).M+sch.dtl(3)*conf.ntplot*vtrans;
   part(ipart).N=part(ipart).N+sch.dtl(3)*conf.ntplot*vtrans;
   part(ipart).P=part(ipart).P+sch.dtl(3)*conf.ntplot*vtrans;
   part(ipart).Q=part(ipart).Q+sch.dtl(3)*conf.ntplot*vtrans;
  
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % Rotation & deformation
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  
 
   [G,e,w]=grad_vit(y(1:sch.nlt(1)+sch.nlt(2)),peq,sch); 
   
   Gl=[[G(lu,lp) G(lu,lr)];[G(lv,lp) G(lv,lr)]];
   
   part(ipart).N=part(ipart).N+sch.dtl(3)*conf.ntplot*Gl*(part(ipart).N-part(ipart).M);
   part(ipart).P=part(ipart).P+sch.dtl(3)*conf.ntplot*Gl*(part(ipart).P-part(ipart).M);
   part(ipart).Q=part(ipart).Q+sch.dtl(3)*conf.ntplot*Gl*(part(ipart).Q-part(ipart).M);
   
 end
   
   
 end