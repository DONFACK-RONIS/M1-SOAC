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
%              2d model
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

sch.nv=1;
sch.output=1;

for iv=1:sch.nv
    
 sch.iv=iv;
 
% Change here the numerical schemes ==>
 sch.type (iv).time ='RK3';  
 sch.type (iv).syst ='--';  
 sch.type (iv).space='UP3';
 sch.type (iv).diff ='--';
 sch.type (iv).div  ='--';
 sch.type (iv).grad ='--';
 sch.type (iv).cor  ='--';
 
 sch.gamma(iv)      =0.1;    % Robert-Asselin filter amploitude for LF scheme
 sch.diff (iv).x    =1e-5;   % Diffusivity in x-direction
 sch.diff (iv).y    =1e-5;   % Diffusivity in y-direction
 
 if strcmpi(sch.type(iv).time,'LF')    | strcmpi(sch.type(iv).time,'AB2')...
  | strcmpi(sch.type(iv).time,'ABMPC') | strcmpi(sch.type(iv).time,'AM2')
    sch.ntstp(iv)=2;
 elseif strcmpi(sch.type(iv).time,'AB3') | strcmpi(sch.type(iv).time,'AM3')
   sch.ntstp(iv)=3;
 else
   sch.ntstp(iv)=1;
 end
 
end
