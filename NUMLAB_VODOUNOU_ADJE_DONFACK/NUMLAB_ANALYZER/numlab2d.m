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

clear
numlab_path
numlab_fig

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initializations:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
init_sch_2d
sch.conf='tests_2d';
init_tests_2d
output_ascii('NUMLAB Analyzer (2D)',peq,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% RHS Matrices
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
rhs_2d  =mat_step(1,1,peq,sch);
%space_2d=mat_step(0,1,peq,sch);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compass plot for rhs matrix
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
compass_plot(1,3,rhs_2d,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Absolute stability
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
timestep_analysis (1,2,peq,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Truncature (1D)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
sch_copy=sch;
peq_copy=peq;
%init_sch_1d
sch.conf='tests_2d';
init_tests_1d
spacetime_analysis (4,2,peq,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Dispersion equation (1D)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dispersion_eq(5,2,peq,sch)
sch=sch_copy;
peq=peq_copy;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Run configuration: spike 2d
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
conf_spike_2d(10,peq,rhs_2d,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Run configuration: shear 2d
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
conf_shear_2d(20,peq,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Print Figure in file
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
iprint=0;
figure(20)
if (iprint==1) 
    set(gcf, 'Color', 'w');export_fig 'Fig_Shear2d.png' % -nocrop 
end
figure(10)
if (iprint==1) 
    set(gcf, 'Color', 'w');export_fig 'Fig_Spike2d.png' % -nocrop 
end
figure(5)
if (iprint==1) 
    set(gcf, 'Color', 'w');export_fig 'Fig2b.png' % -nocrop 
end
figure(4)
if (iprint==1) 
    set(gcf, 'Color', 'w');export_fig 'Fig2a.png' % -nocrop 
end
figure(3)
if (iprint==1) 
    set(gcf, 'Color', 'w');export_fig 'Fig1c.png' % -nocrop 
end
figure(2)
if (iprint==1) 
set(gcf, 'Color', 'w');export_fig 'Fig1b.png' % -nocrop 
end
figure(1)
if (iprint==1) 
    set(gcf, 'Color', 'w');export_fig 'Fig1a.png' % -nocrop 
end



