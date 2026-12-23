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
%              1d model
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
sch.nv=1;
sch.output=1;

iv=1;
sch.iv=iv;

% Change here the numerical schemes ==>
sch.type(iv).time  ='RK3';    
sch.type(iv).space ='0D';
sch.type(iv).diff  ='--';
sch.type (iv).syst ='--';  
sch.type (iv).div  ='--';
sch.type (iv).grad ='--';
sch.type (iv).cor  ='--';

sch.alpha(iv)  =-0.1;     % Alpha coef. in your ODE.
sch.gamma(iv)  = 0.3;     % Robert-Asselin filter amploitude for LF scheme
sch.diff (iv).x=0;        % Diffusivity


if strcmpi(sch.type(iv).time,'LF')    | strcmpi(sch.type(iv).time,'AB2')...
 | strcmpi(sch.type(iv).time,'ABMPC') | strcmpi(sch.type(iv).time,'AM2')
   sch.ntstp(iv)=2;
elseif strcmpi(sch.type(iv).time,'AB3') | strcmpi(sch.type(iv).time,'AM3')
   sch.ntstp(iv)=3;
else
   sch.ntstp(iv)=1;
end

if strcmpi(sch.type(iv).diff,'HAR_LW') & ~strcmpi(sch.type(iv).space,'C2')
   'Lax-Wendroff scheme should be associated to C2 advection !'
end

if strcmpi(sch.type(iv).diff,'HAR2_UP3') & ~strcmpi(sch.type(iv).space,'C4')
   'HAR2_UP3 should be associated to C4 advection !'
end

