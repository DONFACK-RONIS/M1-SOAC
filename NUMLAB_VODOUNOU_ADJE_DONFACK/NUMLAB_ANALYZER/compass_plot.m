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

function compass_plot(ip,iflag,mat,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Eigenvectors and eigenvalues are computed
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[V,D]=eig(full(mat));
%size(mat)
%rk=sprank(mat)
%[V,D]=eigs(mat,rk);
%[V,D]=eigs(mat,100,'lr');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 6 digits only
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

D=diag(D);
num_dig = 6;
D=round(D*(10^num_dig))/(10^num_dig);
DI=D;
DI=DI(abs(DI)>1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plots
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

h=figure(ip);subplot(1,1,1);hold off

if iflag==1
   set(h,'Name','Matrix Time-Stepping Properties (Figure 1a)')
   set(h,'NumberTitle','off')
   set(h,'units','normalized')
   set(h,'Position',sch.figpos0d(1).ij0)
   subplot(1,4,1)
elseif iflag==2
   set(h,'Name','Matrix Time-Stepping Properties (Figure 1a)')
   set(h,'NumberTitle','off')
   set(h,'units','normalized')
   set(h,'Position',sch.figpos1d(1).ij0)
   subplot(1,4,1)
elseif iflag==3
   set(h,'Name','Matrix Time-Stepping Properties (Figure 1a)')
   set(h,'NumberTitle','off')
   set(h,'units','normalized')
   set(h,'Position',sch.figpos2d(1).ij0)
   subplot(1,2,1)
else
   set(h,'Name','SW Matrix Shape & Eigenvalues')
   set(h,'NumberTitle','off')
   set(h,'units','normalized')
   set(h,'Position',sch.figpossw(1).ij0)
   subplot(1,2,1)
end
spy(mat)
title('Matrix Shape')

if iflag==1 |iflag==2 |iflag==3 
   subplot(1,4,2)
else
   subplot(1,2,2)
end
   
compass(D)
hold on
compass(DI,'r')
title('Eigenvalue(s)')
end