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

function conf_sine_1d (ip,peq,mat,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
init_sine_1d

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Movie plot
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
h6=figure(ip);
subplot(1,1,1);hold off
set(h6,'Name','1D Wave Configuration')
set(h6,'NumberTitle','off')
set(h6,'units','normalized')
set(h6,'Position',sch.figpos1d(7).ij0)

subplot(3,1,1)
hold off
plot(real(y0(1:sch.nl(iv))),'r')
hold on
plot(real(y0(1:sch.nl(iv))),'r+')
set(gca,'YLim',[-1.2 1.2])

subplot(3,1,2)
hold off
plot(imag(y0(1:sch.nl(iv))),'r')
hold on
plot(imag(y0(1:sch.nl(iv))),'r+')
set(gca,'YLim',[-1.2 1.2])

subplot(3,1,3)
hold off
plot(abs(y0(1:sch.nl(iv))),'r')
hold on
plot(abs(y0(1:sch.nl(iv))),'r+')
set(gca,'YLim',[0.5 1.5])

%--------------------------------------------------------------------------
% Time loop
%--------------------------------------------------------------------------

for it=1:sch.nt
   y0=mat*y0;
   y0_ana=exp(i*(conf.k0*([1:sch.nl(iv)]*sch.dx-peq.U*it*sch.dt)))';
   
   pause(sch.pause)
   
   figure(ip)
   subplot(2,1,1)
   hold off
   plot(real(y0(1:sch.nl(iv))),'b+-')
   hold on
   plot(real(y0_ana),'ro-')
   set(gca,'YLim',[-1.2 1.2])
   %xlabel('\Deltax')
   ylabel('Y(x,t) (Real)')
   legend('Num. Sol.','Ana. Sol')
   
   subplot(2,1,2)
   hold off
   plot(imag(y0(1:sch.nl(iv))),'b+-')
   hold on
   plot(imag(y0_ana),'ro-')
   set(gca,'YLim',[-1.2 1.2])
   xlabel('\Deltax')
   ylabel('Y(x,t) (Imag)')
   legend('Num. Sol.','Ana. Sol')
   
   %subplot(2,1,3)
   %hold off
   %plot(abs(y0(1:sch.nl(iv))),'b')
   %hold on
   %plot(abs(y0(1:sch.nl(iv))),'b+')
   %plot(abs(y0_ana),'r')
   %plot(abs(y0_ana),'ro')
   %set(gca,'YLim',[0.5 1.5])
end

end
