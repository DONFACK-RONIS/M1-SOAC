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

function [ifl_stab,stab_th] = myfun(mur,mui,sch)

iv=sch.iv;

ifl_stab=1;

mu=mur+i*mui;

if strcmpi(sch.type(iv).time,'FW')
 stab_th=1+mu;

elseif strcmpi(sch.type(iv).time,'BW')
 stab_th=1/(1-mu);

elseif strcmpi(sch.type(iv).time,'LF')
 stab_th(1)=sch.gamma(iv)+mur+i*mui-sqrt((1-sch.gamma(iv))^2+(mur+mui*i)^2);
 stab_th(2)=sch.gamma(iv)+mur+i*mui+sqrt((1-sch.gamma(iv))^2+(mur+mui*i)^2);
 stab_ampth=abs  (stab_th);
 stab_phth =angle(stab_th);


elseif strcmpi(sch.type(iv).time,'TZ')
 stab_th=(1+mu/2)/(1-mu/2);
 stab_ampth=abs  (stab_th);
 stab_phth =angle(stab_th);

elseif strcmpi(sch.type(iv).time,'RK2')
 stab_th=1+mu+mu^2/2;

elseif strcmpi(sch.type(iv).time,'RK3')
 stab_th=1+mu+mu^2/2+mu^3/6;

%if strcmpi(sch.type(iv).time,'AB2')
 %g2=2+3*mu;
 %stab_th(1)=0.25*(g2+sqrt((1-g2)^2-8*mu));
 %stab_th(2)=0.25*(g2-sqrt((1-g2)^2-8*mu));
 
%end

else
    ifl_stab=0;
    stab_th=0;
end