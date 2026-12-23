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
init_sch_1d
sch.conf='tests_1d';
init_tests_1d
output_ascii('NUMLAB Analyzer (1D)',peq,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% RHS Matrices
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
rhs_1d  =mat_step(1,1,peq,sch);
space_1d=mat_step(0,1,peq,sch);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compass plot for rhs matrix
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
compass_plot (1,2,rhs_1d,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Absolute stability
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
timestep_analysis (1,2,peq,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Truncature
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
spacetime_analysis (4,2,peq,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Dispersion equation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dispersion_eq (5,2,peq,sch)
output_ascii('Dispersion (1D)',peq,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Evolution of spike
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
conf_spike_1d(10,peq,rhs_1d,sch)
output_ascii('Spike (1D)',peq,sch);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Evolution of a sine wave
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
conf_sine_1d (20,peq,rhs_1d,sch)
output_ascii('Sine (1D)',peq,sch);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Print Figure in file
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
iprint=0;
figure(20)
if (iprint==1) 
    set(gcf, 'Color', 'w');export_fig -c[10,10,10,10] 'Fig_Wave1d.png' % -nocrop 
end
figure(10)
if (iprint==1) 
    set(gcf, 'Color', 'w');export_fig -c[10,10,10,10] 'Fig_Spike1d.png' % -nocrop 
end
figure(5)
if (iprint==1) 
    set(gcf, 'Color', 'w');export_fig -c[10,10,10,10] 'Fig2b_1d.png' % -nocrop 
end
figure(4)
if (iprint==1) 
    set(gcf, 'Color', 'w');export_fig -c[10,10,10,10] 'Fig2a_1d.png' % -nocrop 
end
figure(3)
if (iprint==1) 
    set(gcf, 'Color', 'w');export_fig -c[10,10,10,10] 'Fig1c_1d.png' % -nocrop 
end
figure(2)
if (iprint==1) 
    set(gcf, 'Color', 'w');export_fig -c[10,10,10,10] 'Fig1b_1d.png' % -nocrop 
end
figure(1)
if (iprint==1) 
    set(gcf, 'Color', 'w');export_fig -c[10,10,10,10] 'Fig1a_1d.png' % -nocrop 
end



