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

function conf_shear_2d(ip,peq,sch)


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
init_shear_2d

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Maxtrix reconstruction
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
mat=mat_step(1,1,peq,sch);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initializes particles
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  
npart=4;
part=0;
part=particles_init_2d(0,npart,part,peq,sch);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Movie plot
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

h6=figure(ip);
subplot(1,1,1);hold off
set(h6,'Name','2D Shear-Stress Configuration')
set(h6,'NumberTitle','off')
set(h6,'units','normalized')
set(h6,'Position',sch.figpos2d(7).ij0)

%--------------------------------------------------------------------------
% Time loop
%--------------------------------------------------------------------------

for it=1:sch.nt
    
   y=mat*y;
   pause(sch.pause)
   
   %-----------------------------------------------------------------------
   % Computes variables for diag
   %-----------------------------------------------------------------------
   diag_var_2d
   
   %--------------------------------------------------------------------------
   % Evolution of the particules:
   %--------------------------------------------------------------------------
   if mod(it,conf.ntplot*part(1).ntreinit) == 0
     part=particles_init_2d(1,npart,part,peq,sch);
   end
   part=particles_evol_2d(npart,part,peq,sch,conf,y);
   
   %-----------------------------------------------------------------------
   % Plots
   %-----------------------------------------------------------------------
   figure (ip)
   hold off
   quiver(sch.xy(1).x,sch.xy(1).y,yp,0*yp)
   hold on
   particles_plot(npart,part,peq,sch,conf);
   
   set(gca,'XLim',[0-sch.dx max(max(sch.xy(iv).x+sch.dx))])
   set(gca,'YLim',[0-sch.dy max(max(sch.xy(iv).y+sch.dy))])
   xlabel('x (m)')
   ylabel('z (m)')
   
   
end

end