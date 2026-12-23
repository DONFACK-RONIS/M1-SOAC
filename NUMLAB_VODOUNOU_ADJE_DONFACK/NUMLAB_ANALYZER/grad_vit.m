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

function [G,e,w]=grad_vit(vit,peq,sch)

iv=3;
ivu=1;
ivv=2;

G=zeros(sch.nl(1)+sch.nl(2),sch.nl(3)+sch.nl(4));
e=zeros(sch.nl(1)+sch.nl(2),sch.nl(3)+sch.nl(4));
w=zeros(sch.nl(1)+sch.nl(2),sch.nl(3)+sch.nl(4));

% Attention!!!! iv=3 et iv=4 doivent avoir la meme taille!
for lp=1:sch.nl(3)

  is=sch.l2i(3).i(lp);
  js=sch.l2j(3).j(lp);
  ks=sch.l2k(3).k(lp);
  
  lu    =sch.ijk2l(1).l(mod(is  -1,sch.nx(1))+1,mod(js  -1,sch.ny(1))+1,ks); 
  lv    =sch.ijk2l(2).l(mod(is  -1,sch.nx(1))+1,mod(js  -1,sch.ny(1))+1,ks); 
  
  lu_ip1=sch.ijk2l(1).l(mod(is+1-1,sch.nx(1))+1,mod(js  -1,sch.ny(1))+1,ks);
  lv_jp1=sch.ijk2l(2).l(mod(is  -1,sch.ny(2))+1,mod(js+1-1,sch.ny(2))+1,ks);
  
  G(           lu,           lp)=(vit(lu_ip1)-vit(lu))/sch.dx;
  G(sch.nlt(1)+lv,sch.nlt(3)+lp)=(vit(sch.nlt(1)+lv_jp1)-vit(sch.nlt(1)+lv))/sch.dy;
  
end

for lr=1:sch.nl(4)

  is=sch.l2i(4).i(lr);
  js=sch.l2j(4).j(lr);
  ks=sch.l2k(4).k(lr);
  
  lu    =sch.ijk2l(1).l(mod(is  -1,sch.nx(1))+1,mod(js  -1,sch.ny(1))+1,ks); 
  lv    =sch.ijk2l(2).l(mod(is  -1,sch.nx(1))+1,mod(js  -1,sch.ny(1))+1,ks); 
  
  lu_jm1=sch.ijk2l(1).l(mod(is  -1,sch.nx(1))+1,mod(js-1-1,sch.ny(1))+1,ks);
  lv_im1=sch.ijk2l(2).l(mod(is-1-1,sch.nx(2))+1,mod(js  -1,sch.ny(2))+1,ks);
   
  G(           lu,sch.nlt(3)+lr)=(vit(lu)-vit(lu_jm1))/sch.dy;
  G(sch.nlt(1)+lv,lr           )=(vit(sch.nlt(1)+lv)-vit(sch.nlt(1)+lv_im1))/sch.dx;
  
end

e=0.5*(G+transpose(G));
w=0.5*(G-transpose(G));



end
