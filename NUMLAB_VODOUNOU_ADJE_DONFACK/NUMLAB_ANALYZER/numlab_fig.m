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


dfx=0.01; %0.025
dfy=0.02; %0.025
fx=0.9; %0.4;   %0.6
fy=0.6; %0.3;   %0.4

sch.figpos0d(1).ij0=[0.0     dfy fx fy];
sch.figpos0d(2).ij0=[dfx   2*dfy fx fy];
sch.figpos0d(3).ij0=[2*dfx 3*dfy fx fy];

sch.figpos1d(1).ij0=[0.0     dfy fx fy];
sch.figpos1d(2).ij0=[dfx   2*dfy fx fy];
sch.figpos1d(3).ij0=[2*dfx 3*dfy fx fy];
sch.figpos1d(4).ij0=[3*dfx 4*dfy fx fy];
sch.figpos1d(5).ij0=[4*dfx 5*dfy fx fy];
sch.figpos1d(6).ij0=[5*dfx 6*dfy fx fy];
sch.figpos1d(7).ij0=[6*dfx 7*dfy fx fy];

sch.figpos2d(1).ij0=[0.0     dfy fx fy];
sch.figpos2d(2).ij0=[dfx   2*dfy fx fy];
sch.figpos2d(3).ij0=[2*dfx 3*dfy fx fy];
sch.figpos2d(4).ij0=[3*dfx 4*dfy fx fy];
sch.figpos2d(5).ij0=[4*dfx 5*dfy fx fy];
sch.figpos2d(6).ij0=[5*dfx 6*dfy fx fy];
sch.figpos2d(7).ij0=[6*dfx 7*dfy fx fy];


sch.figpossw(1).ij0=[0.0     dfy fx fy];
sch.figpossw(2).ij0=[dfx   2*dfy fx fy];
sch.figpossw(3).ij0=[2*dfx 3*dfy fx fy];
sch.figpossw(4).ij0=[3*dfx 4*dfy fx fy];
sch.figpossw(5).ij0=[4*dfx 5*dfy fx fy];
sch.figpossw(6).ij0=[5*dfx 6*dfy fx fy];
sch.figpossw(7).ij0=[6*dfx 7*dfy fx fy];
