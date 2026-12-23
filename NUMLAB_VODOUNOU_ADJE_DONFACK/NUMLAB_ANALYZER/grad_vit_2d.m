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

iv=1;
ivu=1;
ivv=1;

G=zeros(sch.nl(1),sch.nl(1));
e=zeros(sch.nl(1),sch.nl(1));
w=zeros(sch.nl(1),sch.nl(1));

% Attention!!!! iv=3 et iv=4 doivent avoir la meme taille!
for lp=1:sch.nl(1)

  is=sch.l2i(1).i(lp);
  js=sch.l2j(1).j(lp);
  ks=sch.l2k(1).k(lp);
  
  lu    =sch.ijk2l(1).l(mod(is  -1,sch.nx(1))+1,mod(js  -1,sch.ny(1))+1,ks); 
  lv    =sch.ijk2l(1).l(mod(is  -1,sch.nx(1))+1,mod(js  -1,sch.ny(1))+1,ks); 
  
  %lu_ip1=sch.ijk2l(1).l(mod(is+1-1,sch.nx(1))+1,mod(js  -1,sch.ny(1))+1,ks);
  %lv_jp1=sch.ijk2l(2).l(mod(is  -1,sch.ny(2))+1,mod(js+1-1,sch.ny(2))+1,ks);
  
  G(           lu,lp           )=0;
  G(sch.nlt(1)+lu,sch.nlt(1)+lp)=0;
  
end

for lr=1:sch.nl(1)

  is=sch.l2i(1).i(lr);
  js=sch.l2j(1).j(lr);
  ks=sch.l2k(1).k(lr);
  
  lu    =sch.ijk2l(1).l(mod(is  -1,sch.nx(1))+1,mod(js  -1,sch.ny(1))+1,ks); 
  %lv    =sch.ijk2l(1).l(mod(is  -1,sch.nx(1))+1,mod(js  -1,sch.ny(1))+1,ks); 
  
  lu_jm1=sch.ijk2l(1).l(mod(is  -1,sch.nx(1))+1,mod(js-1-1,sch.ny(1))+1,ks);
  %lv_im1=sch.ijk2l(2).l(mod(is-1-1,sch.nx(2))+1,mod(js  -1,sch.ny(2))+1,ks);
   
  G(           lu,sch.nlt(1)+lr)=(vit(lu)-vit(lu_jm1))/sch.dy;
  G(sch.nlt(1)+lu,lr           )=0;
  %[ is js vit(lu) vit(lu_jm1) sch.dy]
  %G(          lu,sch.nl(1)+lr)
  
end

e=0.5*(G+transpose(G));
w=0.5*(G-transpose(G));


end
