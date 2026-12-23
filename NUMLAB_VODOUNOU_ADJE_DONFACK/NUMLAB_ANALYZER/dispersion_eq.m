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

function dispersion_eq (ip,iflag,peq,sch)

nd=10;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Loop 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for il=1:nd+1
    
%-----------------------------------------------
% Evolution of the grid
%-----------------------------------------------
k(il)=2*pi/sch.dx/(nd+3-il);  % Attention sch.dx=1 uniquement!!!!
L0=nd+3-il;
L00(il)=L0;

schl=sch;
schl.nx=L0*2;
schl.nl (sch.iv)=schl.nx;
schl.nlt(sch.iv)=schl.nl(sch.iv)*schl.ntstp(sch.iv);

%-----------------------------------------------
% Computes Matrices
%-----------------------------------------------
rhs  =mat_step(1,1,peq,schl);
schl.type(sch.iv).time='FW';
space=mat_step(0,1,peq,schl);
schl.type(sch.iv).time=sch.type(sch.iv).time;

%-----------------------------------------------
% Numerical solution (y1,y2)
%-----------------------------------------------
clear y1 y2 z z0 y1b
y1(1:schl.nx,1)=exp(i*(k(il)*([1:schl.nx]*schl.dx-peq.U*0*schl.dt)));
if schl.ntstp(sch.iv) >=2 
 y1(schl.nx+1:2*schl.nx,1)=exp(i*(k(il)*([1:schl.nx]*schl.dx+peq.U*1*schl.dt)));
end
if schl.ntstp(sch.iv) >=3 
 y1(2*schl.nx+1:3*schl.nx,1)=exp(i*(k(il)*([1:schl.nx]*schl.dx+peq.U*2*schl.dt)));
end

%-----------------------------------------------
% In case Leap-Frog
%-----------------------------------------------
if strcmpi(sch.type(sch.iv).time,'LF')
   z=y1;
   y2=y1;
   %z0=z;
   for it=1:20
    y20=y2;
    z0=z;
    z=rhs*z0;
    y2=rhs*y20;
   end
else
% %  z=y1;
% %  %z0=z;
% %  for it=1:20
% %   z0=z;
% %   z=rhs*z;
    y20=y1;
    z0=y1;
    z=rhs*y1;
    y2=rhs*y1;
% %  end
end

%-----------------------------------------------
% Differential-difference equation (y3)
%-----------------------------------------------
y3=space*y1;

%-----------------------------------------------
% Angle and amplitude
%-----------------------------------------------
%ph1=angle(y1);
%ph2=angle(y2);

if strcmpi(sch.type(sch.iv).time,'LF')
   am=sqrt(abs(z(1:schl.nx))./abs(z0(schl.nx+1:2*schl.nx)));
else
   am=abs(z(1:schl.nx))./abs(z0(1:schl.nx));
end
am2=abs(y3(1:schl.nx)).*abs(y1(1:schl.nx));

%-----------------------------------------------
% Computes diagnostics
%-----------------------------------------------
if strcmpi(sch.type(sch.iv).time,'LF')
  %dphl=i*y2(1:schl.nx).*conj(y20(schl.nx+1:2*schl.nx))/schl.dtl(sch.iv); 
  dphl=-angle(y2(1:schl.nx).*conj(y20(schl.nx+1:2*schl.nx)))/schl.dtl(sch.iv); 
else
  %dphl=i*y2(1:schl.nx).*conj(y20(1:schl.nx))/schl.dtl(sch.iv); 
  dphl=-angle(y2(1:schl.nx).*conj(y20(1:schl.nx)))/schl.dtl(sch.iv); 
end
dphl2=i*y3(1:schl.nx).*conj(y1(1:schl.nx))/schl.dtl(sch.iv); 
%dphl2=-angle(y3(1:schl.nx).*conj(y1(1:schl.nx)))/schl.dtl(sch.iv); 

%dph(il) =real(dphl(4))/peq.U;  % Normalisation!
%dph2(il)=real(dphl2(4))/peq.U;
dph(il) =dphl(4)/peq.U;  % Normalisation!
dph2(il)=real(dphl2(4))/peq.U;

dam(il)=am(4);
dam2(il)=am(4);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Group velocity
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
cg=diff(dph)./diff(k);
cg2=diff(dph2)./diff(k);
kg=k(1:end-1)+diff(k)/2;

nor=pi/schl.dx;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plots
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
h4=figure(ip);subplot(1,1,1);hold off
set(h4,'Name','Matrix Space-Time Properties (Figure 2b)')
set(h4,'NumberTitle','off')
set(h4,'units','normalized')
if iflag == 1
   set(h4,'Position',sch.figpos1d(5).ij0)
elseif iflag == 2
   set(h4,'Position',sch.figpos2d(5).ij0)
elseif iflag == 3
   set(h4,'Position',sch.figpossw(5).ij0)
end

subplot(4,1,1)
hold off
plot(k(1:end)/nor,dam(1:end),'+-')
hold on
plot(k(1:end)/nor,dam2(1:end),'ro-')
plot([0 k(end)/nor],ones(1,2),'k--')
grid
ylabel('Amplitude')
set(gca,'XLim',[0 1])
set(gca,'YLim',[0 1.1])
legend('PDE','DDE','Location','SouthWest')
title('Dispersion & Damping')

subplot(4,1,2)
hold off
plot(k(1:end)/nor,dph(1:end)/nor,'+-')
hold on
plot(k(1:end)/nor,dph2(1:end)/nor,'ro-')
plot([0 k(end)/nor],[0 k(end)/nor],'k--')
grid
ylabel('\omega_N / U')
set(gca,'XLim',[0 1])
set(gca,'YLim',[0 1.1*max([1 dph/nor])])
legend('PDE','DDE','Location','NorthWest')

subplot(4,1,3)
hold off
plot(k(1:end)/nor,dph(1:end)./k,'+-')
hold on
plot(k(1:end)/nor,dph2(1:end)./k,'ro-')
plot([0 k(end)/nor],ones(1,2),'k--')
grid
ylabel('c / U')
set(gca,'XLim',[0 1])
set(gca,'YLim',[0 1.1*max([1 dph./k])])
legend('PDE','DDE','Location','SouthWest')

subplot(4,1,4)
hold off
plot(kg(1:end)/nor,cg(1:end),'+-')
hold on
plot(kg(1:end)/nor,cg2(1:end),'ro-')
plot([0 kg(end)/nor],ones(1,2),'k--')
grid
xlabel('k / (\pi/\Deltax)')
ylabel('c_g / U')
set(gca,'XLim',[0 1])
s=get(gca,'YLim');
set(gca,'YLim',[s(1) 1.1*max([1 cg])])
legend('PDE','DDE','Location','SouthWest')

end
