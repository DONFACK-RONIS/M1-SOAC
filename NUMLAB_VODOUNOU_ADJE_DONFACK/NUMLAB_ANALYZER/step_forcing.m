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
% Forcing step
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [y]=step_forcing(type_force,y,peq,sch,conf)

 if strcmpi(type_force,'WIND')
  if conf.windx ~= 0
   y(1:sch.nl(1))=y(1:sch.nl(1))+sch.dtl(1)*conf.windx*sch.Hu(1:sch.nl(1))';
  end
  if conf.windy ~= 0
   y(sch.nlt(1)+1:sch.nlt(1)+sch.nl(2))= ...
   y(sch.nlt(1)+1:sch.nlt(1)+sch.nl(2))+sch.dtl(2)*conf.windy*sch.Hv(1:sch.nl(1))';
  end
 end

end