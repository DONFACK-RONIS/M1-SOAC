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

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Non-linear step
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [y]=step_nl(type_nl,y,peq,sch)

 if strcmpi(type_nl,'FRIC_LIN')
   y(1:sch.nl(1))=y(1:sch.nl(1)) ...
       -sch.fric*y(1:sch.nl(1));
   y(sch.nlt(1)+1:sch.nlt(1)+sch.nl(2))=y(sch.nlt(1)+1:sch.nlt(1)+sch.nl(2)) ...
       -sch.fric*y(sch.nlt(1)+1:sch.nlt(1)+sch.nl(2));
 end
 
 if strcmpi(type_nl,'FRIC_NL')
   y(1:sch.nl(1))=y(1:sch.nl(1)) ...
       -sch.fric*y(1:sch.nl(1)) ...
       .*abs( y(1:sch.nl(1))) ...
       ./sch.Hu(1:sch.nl(1))';
   y(sch.nlt(1)+1:sch.nlt(1)+sch.nl(2))=y(sch.nlt(1)+1:sch.nlt(1)+sch.nl(2)) ...
       -sch.fric*y(sch.nlt(1)+1:sch.nlt(1)+sch.nl(2)) ...
      .*abs(     y(sch.nlt(1)+1:sch.nlt(1)+sch.nl(2))) ...
      ./sch.Hv    (1:sch.nl(2))';
 end
   
end