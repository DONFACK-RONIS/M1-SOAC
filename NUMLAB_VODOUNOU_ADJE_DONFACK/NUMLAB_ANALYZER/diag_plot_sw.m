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

    
    %--------------------------------------------------------------------------
    % Computes SW-state variables
    %--------------------------------------------------------------------------
    diag_var_sw
    
    %--------------------------------------------------------------------------
    % Evolution of the particules:
    %--------------------------------------------------------------------------
    if mod(it,conf.ntplot*part(1).ntreinit) == 0
     part=particles_init(1,npart,part,peq,sch);
    end
    part=particles_evol(npart,part,peq,sch,conf,yvit);
    
    %--------------------------------------------------------------------------
    % Plots bathy
    %--------------------------------------------------------------------------
    figure(ip)
    subplot(2,2,1)
    surf(sch.xy(iv).x,sch.xy(iv).y,-sch.Hpij)
    set(gca,'XLim',[0-sch.dx max(max(sch.xy(iv).x+sch.dx))])
    set(gca,'YLim',[0-sch.dy max(max(sch.xy(iv).y+sch.dy))])
    set(gca,'ZLim',[-peq.H 0])
    view(-30,50)
    xlabel('x (m)')
    ylabel('y (m)')
    zlabel('Bathy (m)')
    title('Bathymetry (m)')
    
    %--------------------------------------------------------------------------
    % Quiver and h-surface plot
    %--------------------------------------------------------------------------
    subplot(2,2,2)
    hold off
    set(gcf, 'renderer', 'zbuffer')
    quiver(sch.xy(iv).x,sch.xy(iv).y,full(yu),full(yv),'k');
    hold on
    particles_plot(npart,part,peq,sch,conf);
   
    h=surf(sch.xy(iv).x,sch.xy(iv).y,full(yh+conf.plot_par3));
    set(gca,'XLim',[0-sch.dx max(max(sch.xy(iv).x+sch.dx))])
    set(gca,'YLim',[0-sch.dy max(max(sch.xy(iv).y+sch.dy))])
    set(gca,'ZLim',[conf.plot_par1 conf.plot_par2])
    colormap(jet)
    view(-30,50)
    xlabel('x (m)')
    ylabel('y (m)')
    zlabel('h (m)')
    title('Flow (1)')

    %--------------------------------------------------------------------------
    %  Computes and plots divergence
    %--------------------------------------------------------------------------
    subplot(2,2,3) 
    surfc(sch.xy(iv).x,sch.xy(iv).y,full(ydp)) 
    view(-30,50)
    xlabel('x (m)')
    ylabel('y (m)')
    zlabel('Divergence')
    title('Divergence')
  
    %--------------------------------------------------------------------------
    % Quiver and h-surface plot
    %--------------------------------------------------------------------------
    subplot(2,2,4)
    hold off
    quiver(sch.xy(iv).x,sch.xy(iv).y,full(yu),full(yv),'k');
    hold on
    [c]=pcolor(sch.xy(iv).x,sch.xy(iv).y,yh);
    shading interp
    %set(t,'LineStyle','none');
    clim = get(gca, 'clim');
    if sch.bathy == 0
       [l,h]=contour(sch.xy(iv).x,sch.xy(iv).y,sch.bathy,'w--'); 
    end
    set(gca, 'clim', clim);  
    particles_plot(npart,part,peq,sch,conf);
    set(gca,'XLim',[0-sch.dx max(max(sch.xy(iv).x+sch.dx))])
    set(gca,'YLim',[0-sch.dy max(max(sch.xy(iv).y+sch.dy))])
    xlabel('x (m)')
    ylabel('y (m)')
    title('Flow (2)')
    