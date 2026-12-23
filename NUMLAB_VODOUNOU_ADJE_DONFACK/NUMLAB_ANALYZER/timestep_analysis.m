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

function timestep_analysis(ip,iflag,peq,sch)

iv=sch.iv;

bfl_zoom =  strcmpi(sch.type(iv).time,'LF') ...
          | strcmpi(sch.type(iv).time,'AB2');

if ~strcmpi(sch.type(iv).space,'0D') & iflag <3
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   % Analyzes space scheme stability
   % This is used when space-scheme are called for
   % in order to study its stability (contour dashed lines
   % in the stability plot).
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   
   % Copy property structures:
   schs=sch;
   peqs=peq;
   
   % FW scheme is used to obtain transition Matrix restricted to Space
   % Schemes:
   schs.type(iv).time='FW';
   
   % Computes Space matrix:
   space1d=mat_step(0,1,peqs,schs);
   
   %--------------------------------------------
   % Computes Space eigenvalues
   %--------------------------------------------
   DS=eig(full(space1d));
   xxx=schs.dx*[0:schs.nl-1];  % Discretisation
   for is=2:schs.nx
       if sch.ntstp(iv) == 2
          p=[exp(i*2*pi*xxx/is/schs.dx) exp(i*(2*pi*xxx/is/schs.dx-peqs.U*schs.dt))];
       elseif sch.ntstp(iv) == 3
          p=[exp(i*2*pi*xxx/is/schs.dx) exp(i*(2*pi*xxx/is/schs.dx+peqs.U*schs.dt)) ...
                                        exp(i*(2*pi*xxx/is/schs.dx+2*peqs.U*schs.dt))];
       else       
          p=exp(i*2*pi*xxx/is/schs.dx);
       end
       mu(is-1)=transpose(space1d*transpose(p))*p'/schs.nx;
       if iflag >2
          mu(is-1)=mu(is-1)/schs.ny;
       end
   end
   mu=mu(1:schs.nx-1);
   mu0=peqs.U*schs.dt/schs.dx;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initializes study of time-stepping
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Stab structure:
stab.n=100;          % Max number of tested points in stability plots.
stab.dxy=0.08;       % Resolution of stability plots.
 
stab.nc=10;          % Max number of tested point in complex circle plot.
stab.dxyc=pi/16;     % Resolution of complex circle plot.

stab.nt=10;                  % Number of time steps.                 
stab.n1=round(stab.nt/3);    % Range of tested-points used to compute
stab.n2=round(stab.nt*2/3);  %       the slpoes.
stab.nnt=50;                 % Number of time-steps computed for global properties.
stab.ir1=3;                  % Upper value for tested points.           
stab.nphy=1;                 % (Flag) Is analytical stability available ? (1 = yes)

% Copy structures:
peqs=peq;
schs=sch;

% New sch(s) structure
schs.type(iv).space='0D';             % Space-schemes are forgotten to study only time-stepping.
schs.nx=1;                            % Initilizes number of points in space.
schs.nl (iv)=schs.nx;                 %     - 
schs.nlt(iv)=schs.nx*schs.ntstp(iv);  %     -


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Loop (1): Absolute Stability from eigenvalues
%    - Figure (ip)
%    - alpha is complex
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for ir=1:stab.n+1
for ii=1:stab.n+1
    
    stab.x(ir,ii)=1e-10+(ir-stab.n/2-1)*stab.dxy;
    stab.y(ir,ii)=(ii-stab.n/2-1)*stab.dxy;
    
    % alpha (ir,ii):
    schs.alpha(iv)=(stab.x(ir,ii)+stab.y(ir,ii)*i)/schs.dt(iv);
 
    %--------------------------------------------
    % Computes matrices
    %--------------------------------------------
    A=mat_step(1,1,peqs,schs);
 
    %--------------------------------------------
    % Computes eigenvalues
    %--------------------------------------------
    D=eig(full(A));
    stab.amp(ir,ii,:)=abs(D);
    stab.ph (ir,ii,:)=angle(D);
 
    [ifl_stab,stab.th]=stab_th(stab.x(ir,ii),stab.y(ir,ii),schs);
 
    if ifl_stab == 1
       stab.ampth(ir,ii,:)=abs  (stab.th);
       stab.phth (ir,ii,:)=angle(stab.th);
       if max(stab.ampth(ir,ii,:)) >1
          stab.ampth(ir,ii,:)=nan;
          stab.phth (ir,ii,:)=nan;
       end
    end
 
    if max(stab.amp(ir,ii,:)) >1
       stab.amp(ir,ii,:)=nan;
       stab.ph (ir,ii,:)=nan;
    end
 
    %--------------------------------------------
    % Another evalutation of stability
    %--------------------------------------------
    %for it=1:stab.nnt+1
    %   psi(it)=exp(schs.alpha(iv)*it*schs.dt(iv));
    %end
    %psi_np1=A*transpose(psi(stab.nnt:-1:stab.nnt-schs.ntstp(iv)+1));
    %stab.amp2(ir,ii)=abs(psi_np1(1))/abs(psi(stab.nnt-1));
end
end

%stab.amp01=0*stab.amp;
%stab.amp01(isnan(stab.amp))=nan;
%stab.amp01(abs(stab.amp)<=1)=-1;
%stab.ph(abs(stab.amp)>1)=nan;
%stab.amp(max(abs(stab.amp(:,:,1)),abs(stab.amp(:,:,2)))>1)=nan;
%stab.amp2(abs(stab.amp2)>1)=nan;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Loop (2): Durran Plot
%    - Figure ip
%    - alpha is complex (pure imaginary)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for ii=1:stab.nc+1
   
    stab.xc(ii)=1e-10;
    stab.yc(ii)=(ii-stab.nc/2-1)*stab.dxyc;
    %stab.yc(ii)=(ii-stab.nc-1)*stab.dxyc;
    schs.alpha(iv)=stab.yc(ii)*i/schs.dtl(iv);

    %--------------------------------------------
    % Computes matrices
    %--------------------------------------------
    A=mat_step(1,1,peqs,schs);
 
    %--------------------------------------------
    % Computes eigenvalues
    %--------------------------------------------
    D=eig(full(A));
 
    ampc  (ii,:)=abs(D);
    compc (ii,:)=D';
    alphac(ii)  =schs.alpha(iv);
    comp0 (ii)  =exp(-schs.alpha(iv)*schs.dt(iv));
 
    if stab.nphy >0 & ii>=1
       comp1(ii*3-2)=nan;
       comp1(ii*3-1)=0;
       comp1(ii*3)=comp0(ii);
       compc1(ii*3,:)=compc(ii,:);
       compc1(ii*3-2,:)=nan;
       compc1(ii*3-1,:)=0;
    end
 
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure (ip, suite): Durran plot
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

subplot(1,2,2);
plot(comp0,'k.')
%plot(comp0,'.','Color',[0.7,0.7,0.7])
axis equal
hold on
plot(comp1,'k-')
%plot(comp1,'-','Color',[0.7,0.7,0.7])
plot(compc1(:,1),'r-')
plot(compc(:,1),'ro')
if schs.ntstp(iv) >=2
   plot(compc(:,2),'r+')
   plot(compc1(:,2),'r-')
end 
if schs.ntstp(iv) >=3
   plot(compc(:,3),'r*')
   plot(compc1(:,3),'r-')
end

for is=4:schs.ntstp(iv)
    plot(compc(:,is),'r*')
    plot(compc1(:,is),'r-')
end
set(gca,'XLim',[-1.5,1.5])
set(gca,'YLim',[-1.5,1.5])

x0=1;
y0=1;
mm=max([1 max(abs(x0)) max(abs(x0)) max(abs(y0)) max(abs(y0))]);
plot([-mm mm],[0 0],'k');
plot([0 0],[-mm mm],'k');
t = 0:pi/100:2*pi;
plot(exp(i*t),'k-')
grid
hold off
xlabel('Real')
ylabel('Imag')
title('Damping and Phase Shift')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Loop (3): Truncture (1) from complete solution
%    - Figure ip+1
%    - alpha is real
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for ir=1:stab.nt
    
    %schs.alpha(iv) = -i*10^(-(stab.ir1-real(ir)/10))*(-1)/schs.dtl(iv);
    schs.alpha(iv) = -i;
    stab.dt(ir)=10^(-(stab.ir1-real(ir)/10)); %*(-1);

    if strcmpi(schs.type(iv).time,'LF')
       stab.dtl(ir)=2*stab.dt(ir);
    else   
       stab.dtl(ir)=  stab.dt(ir);
    end
 
    schs.dt (iv)=stab.dt (ir);
    schs.dtl(iv)=stab.dtl(ir);
  
    %--------------------------------------------
    % Computes matrices
    %--------------------------------------------
    A=mat_step(1,1,peqs,schs);

    %--------------------------------------------
    % Numerical approximation
    %--------------------------------------------
    if schs.ntstp(iv) == 1
       phi(1)=exp(schs.alpha(iv)*schs.dt(iv));
       for it=1:stab.nnt
           phi(it+1)=A*phi(it);
       end
    end
    if schs.ntstp(iv) == 2
       phi(1)=exp(schs.alpha(iv)  *schs.dt(iv));
       phi(2)=exp(schs.alpha(iv)*2*schs.dt(iv));
       for it=2:stab.nnt
           phi(it+1:-1:it)=A*transpose([phi(it:-1:it-1)]);
       end
    end
    if schs.ntstp(iv) == 3
       phi(1)=exp(schs.alpha(iv)  *schs.dt(iv));
       phi(2)=exp(schs.alpha(iv)*2*schs.dt(iv));
       phi(3)=exp(schs.alpha(iv)*3*schs.dt(iv));
       for it=3:stab.nnt
           phi(it+1-1:it-1)=A*transpose([phi(it:-1:it-2)]);
       end
    end
 
    %--------------------------------------------
    % Analytical solution
    %--------------------------------------------
    for it=1:stab.nnt+1
       psi(it)=exp(schs.alpha(iv)*it*schs.dt(iv));
    end
    psi_np1=A*transpose(psi(stab.nnt:-1:stab.nnt-schs.ntstp(iv)+1));
 
    %--------------------------------------------
    % Computes truncature
    %--------------------------------------------
    trunc (ir)=abs (psi(stab.nnt+1)-psi_np1(1))/schs.dtl(iv);                           
    %truncd(ir)=abs (angle(psi(stab.nnt+1)-psi_np1(1)))/schs.dtl(iv);      
    conv  (ir)=abs (psi(stab.nnt+1)-phi(stab.nnt+1)); %/schs.dtl(iv);
    convd (ir)=abs (angle(psi(stab.nnt+1)/phi(stab.nnt+1))); %/schs.dtl(iv);
 
end
 
  
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Loop (4): Truncature (2) from eigenvalues
%    - Figure ip+1
%    - alpha is complex (pure imaginary)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for ir=1:stab.nt
    
    schs.alpha(iv) = -i;
    stab.dt2(ir)=10^(-(stab.ir1-real(ir)/10)); %*(-1);
 
    if strcmpi(schs.type(iv).time,'LF')
       stab.dtl2(ir)=2*stab.dt2(ir);
    else   
       stab.dtl2(ir)=  stab.dt2(ir);
    end
 
    schs.dt (iv)=stab.dt2(ir);
    schs.dtl(iv)=stab.dtl2(ir);

    %--------------------------------------------
    % Computes matrices
    %--------------------------------------------
    A=mat_step(1,1,peqs,schs);
 
    %--------------------------------------------
    % Computes eigenvalues
    %--------------------------------------------
    D=eig(full(A));
    compc2(ir,:)=D';
 
    %--------------------------------------------
    % Computes truncature
    %--------------------------------------------
    for is=1:schs.ntstp(iv)
      trunca(ir,is)=abs(abs(compc2(ir,is))-1); %/schs.dtl(iv);
      truncp(ir,is)=abs(angle(compc2(ir,is))-i*schs.alpha(iv)*schs.dt(iv)); %/schs.dtl(iv);  % ? dtl ?
    end
 
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure (ip+1): Absolute Stability
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%figure(ip+1)
%for im = 1:schs.ntstp(iv)
% ax1=subplot(2,2*schs.ntstp(iv),schs.ntstp(iv)+im);
% contourf(stab.x,stab.y,stab.amp01(:,:,im))
% colormap(ax1,'gray')
% grid
% x0=get(gca,'xtick');
% y0=get(gca,'ytick');
% hold on
% plot([-max(abs(x0)) max(abs(x0))],[0 0],'k');
% plot([0 0],[-max(abs(y0)) max(abs(y0))],'k');
% hold off
% xlabel('\alpha_r \Deltat')
% if im==1  
%     ylabel('\alpha_i \Deltat')
% end
% title('Stability')
%end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure (ip+1): Truncature plots
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


% Log representation:
trunc =log10(trunc);
trunca=log10(trunca);
truncp=log10(truncp);
conv  =log10(conv);
%truncd=log10(truncd);
convd =log10(convd);

h1=figure(ip+1);subplot(1,1,1);hold off
set(h1,'Name','Matrix Time-Stepping Properties (Figure 1b)')
set(h1,'NumberTitle','off')
set(h1,'units','normalized')
if iflag == 1
   set(h1,'Position',sch.figpos0d(2).ij0)
elseif iflag == 2
   set(h1,'Position',sch.figpos1d(2).ij0)
elseif iflag == 3
   set(h1,'Position',sch.figpos2d(2).ij0)
elseif iflag == 4
   set(h1,'Position',sch.figpossw(2).ij0)
end

subplot(2,2+schs.ntstp(iv),1)
qq=real(polyfit(log10(stab.dt(stab.n1:stab.n2)),real(trunc(stab.n1:stab.n2)),1));
plot(log10(stab.dt),real(trunc(:)),'+-')
hold on 
plot(log10(stab.dt(stab.n1:stab.n2)),qq(1)*log10(stab.dt(stab.n1:stab.n2))+qq(2),'ro')
grid
hold off
xlabel('\Deltat (log10)')
ylabel('Truncature Amplitude Error (log10)')
title(['Full Matrix: Slope= ' num2str(real(qq(1)),2)])
 
%subplot(2,2+schs.ntstp(iv),schs.ntstp(iv)+3)
%qq=real(polyfit(log10(stab.dt(stab.n1:stab.n2)),real(truncd(stab.n1:stab.n2)),1));
%plot(log10(stab.dt),real(truncd(:)),'+-')
%hold on 
%plot(log10(stab.dt(stab.n1:stab.n2)),qq(1)*log10(stab.dt(stab.n1:stab.n2))+qq(2),'ro')
%grid
%hold off
%xlabel('\Deltat (log10)')
%ylabel('Truncature Phase Error (log10)')
%title(['Full Matrix: Slope= ' num2str(real(qq(1)),2)])
 
for is=1:schs.ntstp(iv)
    
    subplot(2,2+schs.ntstp(iv),is+1)
    qq=real(polyfit(log10(stab.dt2(stab.n1:stab.n2)),transpose(trunca(stab.n1:stab.n2,is)),1));
    plot(log10(stab.dt2),real(trunca(:,is)),'+-')
    hold on 
    plot(log10(stab.dt2(stab.n1:stab.n2)),qq(1)*log10(stab.dt2(stab.n1:stab.n2))+qq(2),'ro')
    grid
    hold off
    %if is > 1 | schs.ntstp(iv)==1
    %   xlabel('\Deltat (log10)')
    %end
    if is == 1
       ylabel('Eig. Modulus Error (log10)')
    end
    title(['Mode ' num2str(is) ': Slope= ' num2str(real(qq(1)),2)])
    subplot(2,2+schs.ntstp(iv),schs.ntstp(iv)+is+3)
    qq=real(polyfit(log10(stab.dt2(stab.n1:stab.n2)),transpose(truncp(stab.n1:stab.n2,is)),1));
    plot(log10(stab.dt2),real(truncp(:,is)),'+-')
    hold on 
    plot(log10(stab.dt2(stab.n1:stab.n2)),qq(1)*log10(stab.dt2(stab.n1:stab.n2))+qq(2),'ro')
    grid
    hold off
    %if is > 1 | schs.ntstp(iv)==1
        xlabel('\Deltat (log10)')
    %end
    %if is == 1
         ylabel('Eig. Phase Error (log10)')
    %end
    title(['Mode ' num2str(is) ': Slope= ' num2str(real(qq(1)),2)])
      
end

subplot(2,2+schs.ntstp(iv),2+schs.ntstp(iv))
qq=real(polyfit(log10(stab.dt(stab.n1:stab.n2)),real(conv(stab.n1:stab.n2)),1));
plot(log10(stab.dt),real(conv(:)),'+-')
hold on 
plot(log10(stab.dt(stab.n1:stab.n2)),qq(1)*log10(stab.dt(stab.n1:stab.n2))+qq(2),'ro')
grid
hold off
xlabel('\Deltat (log10)')
ylabel('Convergence Amplitude Error (log10)')
title(['Full Matrix: Slope= ' num2str(real(qq(1)),2)])
 
subplot(2,2+schs.ntstp(iv),2*(schs.ntstp(iv)+2))
qq=real(polyfit(log10(stab.dt(stab.n1:stab.n2)),real(convd(stab.n1:stab.n2)),1));
plot(log10(stab.dt),real(convd(:)),'+-')
hold on 
plot(log10(stab.dt(stab.n1:stab.n2)),qq(1)*log10(stab.dt(stab.n1:stab.n2))+qq(2),'ro')
grid
hold off
xlabel('\Deltat (log10)')
ylabel('Convergence Phase Error (log10)')
title(['Full Matrix: Slope= ' num2str(real(qq(1)),2)])

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure (ip+2): Absolute Stability (color map)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%figure(12);subplot(1,1,1); hold off
%subplot(2,2,3)
h2=figure(ip+2);subplot(1,1,1);hold off

set(h2,'Name','Matrix Time-Stepping Properties (Figure 1c)')
set(h2,'NumberTitle','off')
set(h2,'units','normalized')
if iflag == 1
   set(h2,'Position',sch.figpos0d(3).ij0)
elseif iflag == 2
   set(h2,'Position',sch.figpos1d(3).ij0)
elseif iflag == 3
   set(h2,'Position',sch.figpos2d(3).ij0)
elseif iflag == 4
   set(h2,'Position',sch.figpossw(3).ij0)
end

for im = 1:schs.ntstp(iv)
    
    % Numerical evaluation:
    ax2=subplot(1+sch.ifl_stab,2*schs.ntstp(iv),0*schs.ntstp(iv)+im);
    colormap(ax2,'jet')
    contourf(stab.x,stab.y,stab.amp(:,:,im))
    colorbar('horiz','location','SouthOutside')
    grid
    x0=get(gca,'xtick');
    y0=get(gca,'ytick');
    hold on
    if ~strcmpi(sch.type(iv).space,'0D') & iflag <3
       for ii=1:4
           aii=ii*0.5/mu0;
           plot(aii*real(mu), aii*imag(mu),'k--','Marker','.','MarkerSize',2,'LineWidth',1)
           plot(aii*real(mu),-aii*imag(mu),'k--','Marker','.','MarkerSize',2,'LineWidth',1)
       end
       legend('Stability',['\mu\in[' num2str(0.25) ...
                           ',' num2str(2) ']' ] )
    end
    plot([-max(abs(x0)) max(abs(x0))],[0 0],'k');
    plot([0 0],[-max(abs(y0)) max(abs(y0))],'k');
 
    if bfl_zoom 
        set(gca,'XLim',[-1.5 1.5])
        set(gca,'YLim',[-1.5 1.5])
    end
 
    hold off
    xlabel('\alpha_r \Deltat')
    if im==1  
        ylabel('\alpha_i \Deltat')
    end
    title(['Mode ' num2str(im) ': Stability & Damping'])
 
   
    % Analytical evaluation:
    if ifl_stab == 1
       ax2=subplot(1+sch.ifl_stab,2*schs.ntstp(iv),2*schs.ntstp(iv)+im);
       colormap(ax2,'jet')
       contourf(stab.x,stab.y,stab.ampth(:,:,im))
       colorbar('horiz','location','SouthOutside')
       grid
       x0=get(gca,'xtick');
       y0=get(gca,'ytick');
       hold on
       %if ~strcmpi(sch.type(iv).space,'0D') & iflag <3
       %   for ii=1:10
       %       aii=ii*0.2/mu0;
       %       plot(aii*real(mu), aii*imag(mu),'k--','Marker','.','MarkerSize',2,'LineWidth',1)
       %       plot(aii*real(mu),-aii*imag(mu),'k--','Marker','.','MarkerSize',2,'LineWidth',1)
       %   end
       %legend('Stability',['\mu\in[' num2str(0.2) ...
       %                    ',' num2str(1) ']' ] )
       %end
       plot([-max(abs(x0)) max(abs(x0))],[0 0],'k');
       plot([0 0],[-max(abs(y0)) max(abs(y0))],'k');
 
       if bfl_zoom 
          set(gca,'XLim',[-1.5 1.5])
          set(gca,'YLim',[-1.5 1.5])
       end
 
       hold off
       xlabel('\alpha_r \Deltat')
       if im==1  
          ylabel('\alpha_i \Deltat')
       end
       title(['Mode ' num2str(im) ' (theory): Stability & Damping'])
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure (ip+2): Phase plot
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%figure(13);subplot(1,1,1)
%subplot(2,2,4)
stab.ph=stab.ph/pi*180;
if ifl_stab == 1
   stab.phth=stab.phth/pi*180;
end
for im = 1:schs.ntstp(iv)
    
    % Numerical evaluation:
    ax3=subplot(1+sch.ifl_stab,2*schs.ntstp(iv),1*schs.ntstp(iv)+im);
    colormap(ax3,jet)
    contourf(stab.x,stab.y,stab.ph(:,:,im))
    colorbar('horiz','location','SouthOutside')
    grid
    x0=get(gca,'xtick');
    y0=get(gca,'ytick');
    hold on
    %if ~strcmpi(sch.type(iv).space,'0D') & iflag <3
    %   for ii=1:10
    %       aii=ii*0.2/mu0;
    %       plot(aii*real(mu), aii*imag(mu),'k--','Marker','.','MarkerSize',2,'LineWidth',1)
    %       plot(aii*real(mu),-aii*imag(mu),'k--','Marker','.','MarkerSize',2,'LineWidth',1)
    %   end
    %   legend('Stability',['\mu\in[' num2str(0.2) ...
    %                    ',' num2str(1) ']' ] )
    %end
    plot([-max(abs(x0)) max(abs(x0))],[0 0],'k');
    plot([0 0],[-max(abs(y0)) max(abs(y0))],'k');
    if bfl_zoom
        set(gca,'XLim',[-1.5 1.5])
        set(gca,'YLim',[-1.5 1.5])
    end
    hold off
    xlabel('\alpha_r \Deltat')
    %if im==1  
    %    ylabel('\alpha_i \Deltat')
    %end
    title(['Mode ' num2str(im) ': Stability & Phase Shift'])
    
    % Analytical evaluation:
    if ifl_stab == 1
       ax3=subplot(1+sch.ifl_stab,2*schs.ntstp(iv),3*schs.ntstp(iv)+im);
       colormap(ax3,jet)
       contourf(stab.x,stab.y,stab.phth(:,:,im))
       colorbar('horiz','location','SouthOutside')
       grid
       x0=get(gca,'xtick');
       y0=get(gca,'ytick');
       hold on
       %if ~strcmpi(sch.type(iv).space,'0D') & iflag <3
       %   for ii=1:10
       %       aii=ii*0.2/mu0;
       %       plot(aii*real(mu), aii*imag(mu),'k--','Marker','.','MarkerSize',2,'LineWidth',1)
       %       plot(aii*real(mu),-aii*imag(mu),'k--','Marker','.','MarkerSize',2,'LineWidth',1)
       %   end
       %   legend('Stability',['\mu\in[' num2str(0.2) ...
       %                       ',' num2str(1) ']' ] )
       %end
       plot([-max(abs(x0)) max(abs(x0))],[0 0],'k');
       plot([0 0],[-max(abs(y0)) max(abs(y0))],'k');
    
       if bfl_zoom 
          set(gca,'XLim',[-1.5 1.5])
          set(gca,'YLim',[-1.5 1.5])
       end
 
       hold off
       xlabel('\alpha_r \Deltat')
       %if im==1  
       %    ylabel('\alpha_i \Deltat')
       %end
       title(['Mode ' num2str(im) ' (theory): Stability & Phase Shift'])
    end
end

