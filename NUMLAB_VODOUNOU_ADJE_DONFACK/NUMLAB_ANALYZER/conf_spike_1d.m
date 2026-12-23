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

function conf_spike1d(ip,peq,mat,sch)

iv=1;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
init_spike_1d

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Movie plot
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear yc_ana
ycc=y;
for it=1:sch.nt
   tt(it,1)=it*sch.dt;
   ycc=mat*ycc;
   y_ana=zeros(sch.nl(iv)*sch.dxana,1);
   y_ana(mod(round((sch.nl(iv)/2*sch.dxana+peq.U*(it)*sch.dt)/sch.dxana)-1,sch.nl(iv))+1)=1;
   
   yc    (:,it)=ycc(1:sch.nl(iv));
   yc_ana(:,it)=y_ana;
end
ttp=repmat(tt,1,sch.nl(iv));
ttp_ana=repmat(tt,1,sch.nl(iv)*sch.dxana);

x=(0:1:sch.nl(iv)-1);
x_ana=(0:1/sch.dxana:sch.nl(iv)-1-0/sch.dxana);
xp=repmat(x,sch.nt,1);
xp_ana=repmat(x_ana,sch.nt,1);

h5=figure(ip);
subplot(1,1,1);hold off
set(h5,'Name','1D Spike Configuration')
set(h5,'NumberTitle','off')
set(h5,'units','normalized')
set(h5,'Position',sch.figpos1d(6).ij0)

subplot(2,3,1)
contourf(xp_ana,ttp_ana,yc_ana')
xlabel('x (m)')
ylabel('Time (s)')
colorbar('hor','location','NorthOutside')
title('Analytical Solution (\Psi)')

subplot(2,3,4)
contourf(xp,ttp,yc')
xlabel('x (m)')
ylabel('Time (s)')
colorbar('hor','location','NorthOutside')
title('Discret Approximation (\Phi)')

subplot(2,3,2)
surf(xp_ana,ttp_ana,yc_ana')
xlabel('x (m)')
ylabel('Time (s)')
zlabel('\Psi')
colorbar('hor','location','NorthOutside')
view(-10,40)

subplot(2,3,5)
surfc(xp,ttp,yc')
xlabel('x (m)')
ylabel('Time (s)')
zlabel('\Phi')
colorbar('hor','location','NorthOutside')
view(-10,40)

%--------------------------------------------------------------------------
% Time loop y0(floor(sch.nl(iv)/2))=1;
%--------------------------------------------------------------------------

for it=1:sch.nt
   
   y=mat*y;
   pause(sch.pause)
   
   figure (ip)
   subplot(2,3,3)
   hold off
   plot(x,y(1:sch.nl(iv)),'b+-')
   hold on
   y_ana=zeros(sch.nl(iv)*sch.dxana,1);
   y_ana(mod(round((sch.nl(iv)/2*sch.dxana+peq.U*(it)*sch.dt)/sch.dxana)-1,sch.nl(iv))+1)=1;
   %y_ana(floor(mod((floor(sch.nl(iv)/2)+peq.U*(it)*sch.dt)*sch.dxana-1,sch.nl(iv)*sch.dxana)+1))=1;
   
   plot(x_ana,y_ana,'r')
   
   set(gca,'YLim',[-1.5 1.5])
   xlabel('x (m)')
   ylabel('Solution (x,t)')
   set(gca,'XLim',[x_ana(1) x_ana(end)]);
   set(gca,'YLim',[-0.5 1.1])
   legend('\Phi','\Psi','Location','NorthWest')
   yc    (:,it)=y(1:sch.nl(iv));
   yc_ana(:,it)=y_ana;
end


end