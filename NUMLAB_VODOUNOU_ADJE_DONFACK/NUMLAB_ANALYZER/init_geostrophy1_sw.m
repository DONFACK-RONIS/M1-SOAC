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
% Discretisations 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
sch.nv=3;
sch.dx=2e3;
sch.dy=2e3;
sch.nt=50000;
sch.dt=10;
sch.fric=1.e-5;
sch.nlt_tot=0;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Physical parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
peq.U=0.;
peq.V=0.;
peq.g=9.81;
peq.H=10;
peq.f=5e-4;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initialization of the grid
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

init_discret_sw

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% conferiment parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
conf.rgauss=4*sch.dx;
conf.res=4;
conf.amp=0.01;
conf.ntplot=2000;
conf.plot_par1=-1e-3;
conf.plot_par2=0.03;
conf.plot_par3=3e-2;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initial Conditions (h)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
iv=sch.press;
y0=sparse(sch.nlt_tot,1);

ks=1;
l0=sch.ijk2l(iv).l(floor(sch.nx(iv)/2),floor(sch.ny(iv)/2),1);
i0=floor(sch.nx(iv)/2);
j0=floor(sch.ny(iv)/2);

for is=1:sch.nx(iv)
for js=1:sch.ny(iv)
  l=sch.ijk2l(iv).l(is,js,ks);  
  dist=sqrt((is-i0)^2*sch.dx^2+(js-j0)^2*sch.dy^2);
  y0(sch.nlt(1)+sch.nlt(2)+l)=conf.amp*exp(-dist^8/conf.rgauss^8);
  if sch.ntstp(3) == 2
   y0(sch.nlt(1)+sch.nlt(2)+sch.nl(3)+l)=y0(sch.nlt(1)+sch.nlt(2)+l);
  end
end
end
 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initial Conditions (u,v)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if strcmpi(sch.type(iv).cor,'COR')
 diag_geostrophy
end
y=y0;