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


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initializations of numerical schemes for
%              shallow water model
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

sch.nv=3;
sch.output=1;

for iv=1:sch.nv
    
 sch.iv=iv;
 
% Change here the numerical schemes ==>
 sch.type (iv).time ='FW';  
 sch.type (iv).syst ='FWBW';  
 sch.type (iv).space='--';
 sch.type (iv).diff ='--';
 sch.type (iv).div  ='DIV';
 sch.type (iv).grad ='GRAD';
 sch.type (iv).cor  ='COR';
 
 sch.gamma(iv)      =0.1;      % Robert-Asselin filter amploitude for LF scheme
 sch.diff (iv).x    =1e3;      % Diffusivity in x-direction
 sch.diff (iv).y    =1e3;      % Diffusivity in y-direction
 
 if strcmpi(sch.type(iv).time,'LF')    | strcmpi(sch.type(iv).time,'AB2')...
  | strcmpi(sch.type(iv).time,'ABMPC') | strcmpi(sch.type(iv).time,'AM2')
    sch.ntstp(iv)=2;
 elseif strcmpi(sch.type(iv).time,'AB3') | strcmpi(sch.type(iv).time,'AM3')
   sch.ntstp(iv)=3;
 else
   sch.ntstp(iv)=1;
 end
 
end
