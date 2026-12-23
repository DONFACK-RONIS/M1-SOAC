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

iv=1;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Configuration parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
sch.nt=50;

conf.res=4;
conf.plot_par1=-0.1;
conf.plot_par2=   1;

peq.U=0.05;
peq.V=0.05;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initial condition
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
y0=zeros(sch.nl(iv),1);
y0(sch.ijk2l(sch.iv).l(floor(sch.nx(iv)/2),floor(sch.ny(iv)/2),1))=1;

if sch.ntstp(iv) == 2
   y0=[[y0];[y0]];
elseif sch.ntstp(iv) == 3
   y0=[[y0];[y0];[y0]];
end
y=y0;