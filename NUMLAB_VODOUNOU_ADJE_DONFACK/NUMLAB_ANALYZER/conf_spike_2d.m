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

function conf_spike_2d(ip,peq,mat,sch)


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

init_spike_2d

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Movie plot
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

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
   
   %-----------------------------------------------------------------------
   % Plots
   %-----------------------------------------------------------------------
   h5=figure(ip);
   subplot(1,1,1);hold off
   set(h5,'Name','2D Spike Configuration')
   set(h5,'NumberTitle','off')
   set(h5,'units','normalized')
   set(h5,'Position',sch.figpos2d(6).ij0)

   
   subplot(2,2,1)
   surfc(sch.xy(sch.iv).x,sch.xy(sch.iv).y,yp)
   
   set(gca,'XLim',[0-sch.dx max(max(sch.xy(iv).x+sch.dx))])
   set(gca,'YLim',[0-sch.dy max(max(sch.xy(iv).y+sch.dy))])
   set(gca,'ZLim',[conf.plot_par1 conf.plot_par2])
   colormap(jet)
   view(-30,10)
   box
   xlabel('x (m)')
   ylabel('y (m)')
   zlabel('\Psi')
   title('Numerical Solution')
   
   subplot(2,2,2)
   
   y_anap=zeros(sch.nx(sch.iv)*conf.res,sch.ny(sch.iv)*conf.res);
   
   for is=1:sch.nx(sch.iv)*conf.res
   for js=1:sch.ny(sch.iv)*conf.res
     conf.xres(is,js)=(is-1)*sch.dx/conf.res;
     conf.yres(is,js)=(js-1)*sch.dy/conf.res;
   end
   end
   
   i_sp=floor(mod((sch.nx(sch.iv)/2+peq.U*(it-1)*sch.dt)*conf.res,sch.nx(sch.iv)*conf.res))+1;
   j_sp=floor(mod((sch.ny(sch.iv)/2+peq.V*(it-1)*sch.dt)*conf.res,sch.ny(sch.iv)*conf.res))+1;
   y_anap(i_sp,j_sp)=1;
   
   hold off
   surf(conf.xres,conf.yres,y_anap)
   
   set(gca,'XLim',[0-sch.dx max(max(sch.xy(iv).x+sch.dx))])
   set(gca,'YLim',[0-sch.dy max(max(sch.xy(iv).y+sch.dy))])
   colormap(jet)
   view(-30,10)
   box
   
   xlabel('x (m)')
   ylabel('y (m)')
   zlabel('\Phi')
   title('Analytical Solution')

   subplot(2,2,3)
   contourf(sch.xy(sch.iv).x,sch.xy(sch.iv).y,yp)
   set(gca,'XLim',[0-sch.dx max(max(sch.xy(iv).x+sch.dx))])
   set(gca,'YLim',[0-sch.dy max(max(sch.xy(iv).y+sch.dy))])
   xlabel('x (m)')
   ylabel('y (m)')

   subplot(2,2,4)
   y_anap=zeros(sch.nx(sch.iv)*conf.res,sch.ny(sch.iv)*conf.res);

   for is=1:sch.nx(sch.iv)*conf.res
   for js=1:sch.ny(sch.iv)*conf.res
     conf.xres(is,js)=(is-1)*sch.dx/conf.res;
     conf.yres(is,js)=(js-1)*sch.dy/conf.res;
   end
   end

   i_sp=floor(mod((sch.nx(sch.iv)/2+peq.U*(it-1)*sch.dt)*conf.res,sch.nx(sch.iv)*conf.res))+1;
   j_sp=floor(mod((sch.ny(sch.iv)/2+peq.V*(it-1)*sch.dt)*conf.res,sch.ny(sch.iv)*conf.res))+1;
   y_anap(i_sp,j_sp)=1;

   contourf(conf.xres,conf.yres,-y_anap,2)
   set(gca,'XLim',[0-sch.dx max(max(sch.xy(iv).x+sch.dx))])
   set(gca,'YLim',[0-sch.dy max(max(sch.xy(iv).y+sch.dy))])
   xlabel('x (m)')
   ylabel('y (m)')

   
end

end