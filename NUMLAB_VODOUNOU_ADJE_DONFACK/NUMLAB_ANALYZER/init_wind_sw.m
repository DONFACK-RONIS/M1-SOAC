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
sch.nt=5000;
sch.dt=10;
sch.fric=1.e-5;
sch.nlt_tot=0;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Grid size
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for iv=1:sch.nv
 sch.nx(iv)=16;
 sch.ny(iv)=16;
end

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
% Experiment parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

conf.rgauss   =4*sch.dx;
conf.res      =4;
conf.amp      =0.;
conf.ntplot   =200;
conf.windx    =2e-4;
conf.windy    =0e-4;
conf.plot_par1=-1e-3;
conf.plot_par2=0.3;
conf.plot_par3=3e-1;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initial Conditions (v)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

y0=sparse(sch.nlt_tot,1);

ks=1;

iv=1;
for is=1:sch.nx(iv)
for js=1:sch.ny(iv)
  l =sch.ijk2l(1).l(is,js,ks);
  
  y0(l)=conf.windy/peq.f*sch.Hv(l); 
  
  if sch.ntstp(1) == 2
   y0(sch.nl(1)+l)=y0(l);
  end
end
end

iv=2;
for is=1:sch.nx(iv)
for js=1:sch.ny(iv)
  l =sch.ijk2l(2).l(is,js,ks);
  
  y0(sch.nlt(1)+l)=-conf.windx/peq.f*sch.Hu(l); 
  
  if sch.ntstp(2) == 2
   y0(sch.nlt(1)+sch.nl(2)+l)=y0(sch.nlt(1)+l);
  end
end
end
 
y=y0;