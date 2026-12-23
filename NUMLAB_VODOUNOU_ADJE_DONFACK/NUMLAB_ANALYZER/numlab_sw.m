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
% Initialisations:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
init_sch_sw
sch.conf='tests_sw';
init_tests_sw
output_ascii('NUMLAB Analyzer (SW)',peq,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% RHS Matrices
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if strcmpi(sch.type(iv).time,'RK3') | ...
   strcmpi(sch.type(iv).time,'RK2') | ...
   strcmpi(sch.type(iv).time,'ABM') | ...
   strcmpi(sch.type(iv).time,'AM3') 
   'Not yet written, sorry !'
   return
end
   
if strcmpi(sch.type(iv).time,'RK3')
   sch.stage  = 1;
   sch.nstage = 3;
else
   sch.stage  = 1;
   sch.nstage = 1;
end

rhs_sw  =mat_step_sw(1,1,peq,sch);

if sch.nstage >1 
   sch.stage = 2;
   rhs_sw  =mat_step_sw(1,1,peq,sch);   
end

if sch.nstage >2 
   sch.stage = 3;
   rhs_sw =mat_step_sw(1,1,peq,sch);
end

%space=mat_step(0,1,peq,sch);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compass plot for rhs matrix
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
compass_plot(1,4,rhs_sw,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Run configuration: SW with surface wind forcing
%                    and Taylor column
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
conf_wind_sw       (60,peq,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Run configuration: Geostrophy (1)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
conf_geostrophy1_sw(70,peq,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Run configuration: Geostrophy (2)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
conf_geostrophy2_sw(80,peq,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Print Figure in file
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
iprint=0;
figure(80)
if (iprint==1) 
    set(gcf, 'Color', 'w');export_fig 'Fig_Geo2Sw.png' % -nocrop 
end
figure(70)
if (iprint==1) 
    set(gcf, 'Color', 'w');export_fig 'Fig_Geo1Sw.png' % -nocrop 
end
figure(60)
if (iprint==1) 
    set(gcf, 'Color', 'w');export_fig 'Fig_WindSw.png' % -nocrop 
end
figure(1)
if (iprint==1) 
    set(gcf, 'Color', 'w');export_fig 'Fig_PropSW.png' % -nocrop 
end


