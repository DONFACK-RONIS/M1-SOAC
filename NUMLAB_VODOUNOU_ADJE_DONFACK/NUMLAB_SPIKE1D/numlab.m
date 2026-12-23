%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%         NUMLAB: Numerical Laboratory
%
%        Partial Differential Equation    
%     Plots, Diagnostics & Post-treatments 
%
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MATLAB Parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
pos_w = 0.025;   % To set position of windows
szx_w = 0.5;    % To set size of windows
szy_w = 0.5;
ifig  = 10;      % Ifig is added to the Figure number.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Reads Configuration ID file
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
rdid=numlab_readid('OUTPUT/numlab_id.dat');

dt=str2num(rdid{1});
nt=str2num(rdid{2});
dx=str2num(rdid{3});
nx=str2num(rdid{4});
ifl_conf  =rdid{5};
ifl_time  =rdid{6};
ifl_adv   =rdid{7};
ifl_diff  =rdid{8};

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% ASCII output
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
disp(['  '])
disp(['----------------------------------'])
disp(['   ifl_conf  = ' ifl_conf])
disp(['   ifl_time  = ' ifl_time])
disp(['   ifl_adv   = ' ifl_adv ])
disp(['   ifl_diff  = ' ifl_diff])
disp(['          dt = ' num2str(dt)])
disp(['          nt = ' num2str(dt)])
disp(['          dx = ' num2str(dx)])
disp(['          nx = ' num2str(nx)])
disp(['  '])
disp(['----------------------------------'])

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Reads Configuration ASCII outputs (phi & psi)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
phi0=load('OUTPUT/numlab_phi.dat');
psi0=load('OUTPUT/numlab_psi.dat');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Grid and time variables:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
x = [0:nx-1] * dx;
t = [0:nt-1] * dt;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Resahape phi, psi, x & t ==> Matrices
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
phi=reshape(phi0(:,1),nx,nt)+i*reshape(phi0(:,2),nx,nt);
psi=reshape(psi0(:,1),nx,nt)+i*reshape(psi0(:,2),nx,nt);

if strcmpi(ifl_conf,'SPIKE1D') | strcmpi(ifl_conf,'WAVE1D')
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Figure (1): space-time plot
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    h1=figure(1+ifig);subplot(1,1,1);hold off
    set(h1,'Name','Space-Time Plot')
    set(h1,'NumberTitle','off')
    set(h1,'units','normalized')
    set(h1,'Position',[pos_w pos_w szy_w szx_w])

    subplot(1,2,1)
    contourf(x',t',real(psi)')
    xlabel('x (m)')
    ylabel('Time (s)')
    colorbar('hor','location','SouthOutside')
    title('Analytical Solution (\Psi)')

    subplot(1,2,2)
    contourf(x',t',real(phi)')
    xlabel('x (m)')
    colorbar('hor','location','SouthOutside')
    title('Discret Approximation (\Phi)')

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Figure(2): Movie
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

h2=figure(2+ifig);subplot(1,1,1);hold off
set(h2,'Name','Movie')
set(h2,'NumberTitle','off')
set(h2,'units','normalized')
set(h2,'Position',[2*pos_w 2*pos_w szy_w szx_w])

    for it=1:nt % Time-loop:
    
        h2=figure(2+ifig);subplot(1,1,1);hold off
        set(h2,'Name','Movie')
        set(h2,'NumberTitle','off')
        set(h2,'units','normalized')
        subplot (2,1,1)
        hold off
        plot(x(:),real(psi(:,it)),'ro-')
        hold on
        plot(x(:),real(phi(:,it)),'ko-')
        %xlabel('x (m)')
        ylabel('real(\Psi) & real(\Phi)')
        legend('\Psi','\Phi')
        set(gca,'XLim',[0 x(end)])
        set(gca,'YLim',[-1.1 1.1])
        title(['time = ' num2str(it*dt) ' s'])
    
        subplot (2,1,2)
        hold off
        plot(x(:),imag(psi(:,it)),'ro-')
        hold on
        plot(x(:),imag(phi(:,it)),'ko-')
        xlabel('x (m)')
        ylabel('imag(\Psi) & imag(\Phi)')
        legend('\Psi','\Phi')
        set(gca,'XLim',[0 x(end)])
        set(gca,'YLim',[-1.1 1.1])
        %title(['time = ' num2str(it*dt) ' s'])
        pause(0.01)
    
    end

end

if ~strcmpi(ifl_conf,'SPIKE1D')
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Time evolution:
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    is = max(1,floor(nx/2));
    h5=figure(5+ifig);subplot(1,1,1);hold off
    set(h5,'Name','Time Evolution')
    set(h5,'NumberTitle','off')
    set(h5,'units','normalized')
    set(h5,'Position',[3*pos_w 3*pos_w szy_w szx_w])

    d=abs((phi-psi)./psi);
    d(isinf(d) | isnan(d))=0;

    subplot(2,1,1)
    hold off
    plot(t,real(psi(1,:))','bo-')
    hold on
    plot(t,real(phi(1,:))','b+-')
    plot(t,imag(psi(1,:))','ko--')
    plot(t,imag(phi(1,:))','k+--')
    %xlabel('x (m)')
    ylabel('\Phi^n & \Psi^n')
    legend('Real(\Psi)','Real(\Phi)','Imag(\Psi)','Imag(\Phi)')
    set(gca,'XLim',[0 t(end)])

    subplot(2,1,2)
    plot(t,real(d(1,:))*100,'b+-')
    xlabel('Time (s)')
    ylabel('|| \Phi^n-\Psi^n || / || \Psi^n ||  (%)')
    set(gca,'XLim',[0 t(end)])
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Convergence & Stability
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

is = max(1,floor(nx/2));
np = 4;

for it=1:nt
    normd (it)=norm(phi(:,it)-psi(:,it));
    nphi (it)=norm(phi(:,it));
    npsi(it)=norm(psi(:,it));
end

t2=dt*[0.5:nt-1.5];
for it=1:nt-1
    stabphi (it)=norm(phi(:,it+1))/norm(phi(:,it));
    stabphi2(it)=norm(psi(:,it+1))/norm(psi(:,it));
end

h3=figure(3+ifig);subplot(1,1,1);hold off
set(h3,'Name','Damping & Dispersion')
set(h3,'NumberTitle','off')
set(h3,'units','normalized')
set(h3,'Position',[4*pos_w 4*pos_w szy_w szx_w])

subplot(np,1,1)
plot(t,normd,'+-')
ylabel('E^n = || \Psi^n - \Phi^n ||')

subplot(np,1,2)
hold off
plot(t,nphi/nphi(1),'+-')
hold on
plot(t,npsi/npsi(1),'r--')
ylabel('|| \Phi^n || / || \Phi^1 ||')

subplot(np,1,3)
hold off
plot(t2,(stabphi2-stabphi)./stabphi2*100,'+-')
ylabel({'Err(|| \Phi^n^+^1 || / || \Phi^n ||)','(%)'})

if np == 3
    xlabel('Time (s)')
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Dispersion
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

is = max(1,floor(nx/2));

for it=1:nt-1
    w1=phi(is,it+1)/phi(is,it);
    wn_phi(it)=atan(imag(w1)/real(w1));
    wn_psi(it)=angle(psi(is,it+1)/psi(is,it));
end

subplot(np,1,4)
plot(t2,(1-wn_phi./wn_psi)*100,'b+-')
xlabel('Time (s)')
ylabel({'Err( \omega_N )','(%)'})


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% ASCII outputs:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

disp(['  '])
%disp(['< Error (phi(n+1) / phi(n)) > = ' num2str((mean(stabphi2)-mean(stabphi))/mean(stabphi2)*100) ' %']) 
disp(['< Error (phi(n+1) / phi(n)) > = ' num2str((mean(stabphi2)-mean(stabphi))/mean(stabphi2)*100) ' %']) 
disp(['< Error (omega_N / omega  ) > = ' num2str((1-mean(wn_phi)/mean(wn_psi))*100) ' %']) 
disp(['  '])


figure(3+ifig)
if ~strcmpi(ifl_conf,'SPIKE1D')
   figure(5+ifig)
end
if strcmpi(ifl_conf,'Spike1D') | strcmpi(ifl_conf,'Sine1D')
   figure(2+ifig)
   figure(1+ifig)
end
