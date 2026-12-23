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

function conf_sw_wave (ip,peq,mat,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

sch.nt=10;
conf.x0=2*pi/(sch.dx*sch.nx/4);

y0(1:sch.nx)=transpose(conf(-i*(conf.x0*([1:sch.nx]*sch.dx-peq.Usw*1*sch.dt))));
if sch.ntstp >= 2 
   y0(sch.nx+1:2*sch.nx)=transpose(conf(-i*(conf.x0*([1:sch.nx]*sch.dx+peq.Usw*0*sch.dt))));
end
if sch.ntstp >= 3 
   y0(2*sch.nx+1:3*sch.nx)=transpose(conf(-i*(conf.x0*([1:sch.nx]*sch.dx+peq.Usw*0*sch.dt))));
end
y0(sch.nl+1:sch.nl+sch.nx)=peq.amp*transpose(conf(-i*(conf.x0*([1:sch.nx]*sch.dx-peq.Usw*1*sch.dt))));
if sch.ntstp >= 2
   y0(sch.nl+sch.nx+1:sch.nl+2*sch.nx)=peq.amp*transpose(conf(-i*(conf.x0*([1:sch.nx]*sch.dx+peq.Usw*0*sch.dt))));
end
if sch.ntstp >= 3
   y0(sch.nl+2*sch.nx+1:sch.nl+3*sch.nx)=peq.amp*transpose(conf(-i*(conf.x0*([1:sch.nx]*sch.dx+peq.Usw*0*sch.dt))));
end
y0=transpose(y0);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Movie plot
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
figure(ip)

subplot(3,2,1)
hold off
plot(real(y0(1:sch.nx)),'r')
hold on
plot(real(y0(1:sch.nx)),'r+')
set(gca,'YLim',[-1.2 1.2])
ylabel('Real(v)')

subplot(3,2,2)
hold off
plot(real(y0(sch.nl+1:sch.nl+sch.nx)),'r')
hold on
plot(real(y0(sch.nl+1:sch.nl+sch.nx)),'r+')
set(gca,'YLim',[-1.2*peq.amp 1.2*peq.amp])
ylabel('Real(h)')

subplot(3,2,3)
hold off
plot(imag(y0(1:sch.nx)),'r')
hold on
plot(imag(y0(1:sch.nx)),'r+')
set(gca,'YLim',[-1.2 1.2])
ylabel('Imag(v)')

subplot(3,2,4)
hold off
plot(imag(y0(sch.nl+1:sch.nl+sch.nx)),'r')
hold on
plot(imag(y0(sch.nl+1:sch.nl+sch.nx)),'r+')
set(gca,'YLim',[-1.2*peq.amp 1.2*peq.amp])
ylabel('Imag(h)')

subplot(3,2,5)
hold off
plot(abs(y0(1:sch.nx)),'r')
hold on
plot(abs(y0(1:sch.nx)),'r+')
set(gca,'YLim',[0.5 1.5])
ylabel('Abs(v)')
xlabel('x')

subplot(3,2,6)
hold off
plot(abs(y0(sch.nl+1:sch.nl+sch.nx)),'r')
hold on
plot(abs(y0(sch.nl+1:sch.nl+sch.nx)),'r+')
set(gca,'YLim',[0.5*peq.amp 1.5*peq.amp])
ylabel('Abs(h)')
xlabel('x')
pause (sch.pause)


%--------------------------------------------------------------------------
% Time loop
%--------------------------------------------------------------------------

for it=1:sch.nt
   y0=mat*y0;
   y0_ana(1:sch.nx)=transpose(conf(-i*(conf.x0*([1:sch.nx]*sch.dx-peq.Usw*(it+1)*sch.dt))));
   y0_ana(sch.nl+1:sch.nl+sch.nx)=peq.amp*transpose(conf(-i*(conf.x0*([1:sch.nx]*sch.dx-peq.Usw*(it+1)*sch.dt))));
   pause(sch.pause)
   
   subplot(2,2,1)
   hold off
   plot(real(y0(1:sch.nx)),'b')
   hold on
   plot(real(y0(1:sch.nx)),'b+')
   plot(real(y0_ana(1:sch.nx)),'r')
   plot(real(y0_ana(1:sch.nx)),'ro')
   set(gca,'YLim',[-1.2 1.2])
   ylabel('Real(v)')
   
   subplot(2,2,2)
   hold off
   plot(real(y0(sch.nl+1:sch.nl+sch.nx)),'b')
   hold on
   plot(real(y0(sch.nl+1:sch.nl+sch.nx)),'b+')
   plot(real(y0_ana(sch.nl+1:sch.nl+sch.nx)),'r')
   plot(real(y0_ana(sch.nl+1:sch.nl+sch.nx)),'ro')
   set(gca,'YLim',[-1.2*peq.amp 1.2*peq.amp])
   ylabel('Real(h)')
   
   subplot(2,2,3)
   hold off
   plot(imag(y0(1:sch.nx)),'b')
   hold on
   plot(imag(y0(1:sch.nx)),'b+')
   plot(imag(y0_ana(1:sch.nx)),'r')
   plot(imag(y0_ana(1:sch.nx)),'ro')
   set(gca,'YLim',[-1.2 1.2])
   ylabel('Imag(v)')
   
   subplot(2,2,4)
   hold off
   plot(imag(y0(sch.nl+1:sch.nl+sch.nx)),'b')
   hold on
   plot(imag(y0(sch.nl+1:sch.nl+sch.nx)),'b+')
   plot(imag(y0_ana(sch.nl+1:sch.nl+sch.nx)),'r')
   plot(imag(y0_ana(sch.nl+1:sch.nl+sch.nx)),'ro')
   set(gca,'YLim',[-1.2*peq.amp 1.2*peq.amp])
   ylabel('Imag(h)')
   
   %subplot(3,2,5)
   %hold off
   %plot(abs(y0(1:sch.nx)),'b')
   %hold on
   %plot(abs(y0(1:sch.nx)),'b+')
   %plot(abs(y0_ana(1:sch.nx)),'r')
   %plot(abs(y0_ana(1:sch.nx)),'ro')
   %set(gca,'YLim',[0.5 1.5])
   %ylabel('Abs(v)')
   %xlabel('x')
   
   %subplot(3,2,6)
   %hold off
   %plot(abs(y0(sch.nl+1:sch.nl+sch.nx)),'b')
   %hold on
   %plot(abs(y0(sch.nl+1:sch.nl+sch.nx)),'b+')
   %plot(abs(y0_ana(sch.nl+1:sch.nl+sch.nx)),'r')
   %plot(abs(y0_ana(sch.nl+1:sch.nl+sch.nx)),'ro')
   %set(gca,'YLim',[0.5*peq.amp 1.5*peq.amp])
   %ylabel('Abs(h)')
   %xlabel('x')
end

end