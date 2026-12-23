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

function spacetime_analysis (ip,iflag,peq,sch)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

iv=sch.iv;    
ifl_out=0;    % Additional ASCII outputs.
ifl_plt=0;    % Additional tests

% "trace" structure:
trc.ns=6;     % Parameters for loop ranges.
trc.nt=6;     %       -
%trc.tmax=8;  %       -
trc.dns=1;    % Parameters fot loop step size.
trc.dnt=1;    %       -
trc.L0=1;     % Size of tested domain.

% Copy structures:
peql=peq;
schl=sch;

peql.U=0.2;        % Linear advection velocity.
schl.gamma=0.1;    % Robert-ASselin Fileter amplitude for tested scheme.
 

schl.dx_max=0.5;   % Max grid-size to be studied.
schl.dt_max=1;     % Max time-step to be studied.


if ifl_plt == 1
 figure(6)
 subplot(1,1,1)
 hold off
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Space-time loops
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
trc.ind_max=[(trc.ns-1)/trc.dns+1 (trc.nt-1)/trc.dnt+1];
for isp=1:trc.dns:trc.ns
for ir=1:trc.dnt:trc.nt
  trc.ind=[(isp-1)/trc.dns+1 (ir-1)/trc.dnt+1];
  schl.dtl(iv)=schl.ntstp(iv)*schl.dt;
  schl.nlt_tot=0;
  
  if ifl_out ==1
   disp(['Trunc Eval: ' num2str(isp) ' / ' num2str(ir) ])
  end
  
  %--------------------------------------------
  % Grid size and time step
  %--------------------------------------------
  
  schl.dx=schl.dx_max*2^(-isp+1);
  schl.nx(iv)=round(2*trc.L0/schl.dx);
  
  schl.dt=schl.dt_max*2^(-ir+1);
  %schl.nt=round(trc.tmax/schl.dt);
  if strcmpi(schl.type(iv).time,'LF')
   schl.dtl(iv)=2*schl.dt;
  else   
   schl.dtl(iv)=schl.dt;
  end
  
  schl.nl (iv)=schl.nx(iv);
  schl.nlt(iv)=round(schl.nx(iv)*schl.ntstp(iv));
  schl.nlt_tot=schl.nlt_tot+sch.nlt(iv);

  l=0;
  ks=1;
  for is=1:schl.nx(iv)
  for js=1:schl.ny(iv)
   l=l+1;  
   schl.l2i  (iv).i(l)=is;  
   schl.l2j  (iv).j(l)=js;  
   schl.l2k  (iv).k(l)=ks;  
   schl.ijk2l(iv).l(is,js,ks)=l;
   schl.xy(iv).x(is,js)=(is-1)*schl.dx;
   schl.xy(iv).y(is,js)=(js-1)*schl.dy;
  end
  end
  
%sch.nl (sch.iv)=sch.nx(iv);
%sch.nlt(sch.iv)=sch.nl*sch.ntstp;
  
  trc.dx    (trc.ind(1),trc.ind(2))=schl.dx;
  trc.dt    (trc.ind(1),trc.ind(2))=schl.dt;
  trc.log2dx(trc.ind(1),trc.ind(2))=log2(schl.dx);
  trc.log2dt(trc.ind(1),trc.ind(2))=log2(schl.dt);
  trc.cfl   (trc.ind(1),trc.ind(2))=peql.U*schl.dt/schl.dx;
  trc.nx    (trc.ind(1),trc.ind(2))=schl.nx(iv);

  %--------------------------------------------
  % Computes matrices
  %--------------------------------------------
  rhs3=mat_step(1,1,peql,schl);
  
  %--------------------------------------------
  % Eigenvalues & eigenvectors
  %--------------------------------------------
  D=eig(full(rhs3));
  trc.eig(trc.ind(1),trc.ind(2))=max(max(abs(diag(D))));
  trc.log2eig(trc.ind(1),trc.ind(2))=log2(trc.eig(trc.ind(1),trc.ind(2)));
  
  %--------------------------------------------
  % Time integration & analytical solution
  %            Truncature
  %-------------------------------------------- 

  psi0(1:schl.nl(iv))=...
       sin((2*pi/trc.L0*(([1:schl.nl(iv)]-1)*schl.dx-peql.U*schl.dt)))';
  psi1(1:schl.nl(iv))=...
       sin((2*pi/trc.L0*(([1:schl.nl(iv)]-1)*schl.dx-2*peql.U*schl.dt)))';
  
  if sch.ntstp(iv) >= 2
   psi0(schl.nl(iv)+1:2*schl.nl(iv))=...
        sin((2*pi/trc.L0*(([1:schl.nl(iv)]-1)*schl.dx-0*peql.U*schl.dt)))';
   psi1(schl.nl(iv)+1:2*schl.nl(iv))=...
        sin((2*pi/trc.L0*(([1:schl.nl(iv)]-1)*schl.dx-1*peql.U*schl.dt)))';
  end
  
  if sch.ntstp(iv) >= 3
   psi0(2*schl.nl(iv)+1:3*schl.nl(iv))=...
        sin((2*pi/trc.L0*(([1:schl.nl(iv)]-1)*schl.dx+1*peql.U*schl.dt)))';
   psi1(2*schl.nl(iv)+1:3*schl.nl(iv))=...
        sin((2*pi/trc.L0*(([1:schl.nl(iv)]-1)*schl.dx-0*peql.U*schl.dt)))';
  end
  
  psi2=rhs3*psi0';
     
  phi=psi0';
  
  %--------------------------------------------
  % Time integration & analytical solution
  %            Convergence
  %-------------------------------------------- 
  
  schl.nt=schl.ntstp(iv);
  psi3(1:schl.nl(iv))=...
       sin((2*pi/trc.L0*(([1:schl.nl(iv)]-1)*schl.dx-peql.U*schl.dt*(schl.nt+1))))';
   
  if sch.ntstp(iv) >= 2
    psi3(schl.nl(iv)+1:2*schl.nl(iv))=...
         sin((2*pi/trc.L0*(([1:schl.nl(iv)]-1)*schl.dx-peql.U*schl.dt*(schl.nt+0))))';
  end
  if sch.ntstp(iv) >= 3
    psi3(2*schl.nl(iv)+1:3*schl.nl(iv))=...
         sin((2*pi/trc.L0*(([1:schl.nl(iv)]-1)*schl.dx-peql.U*schl.dt*(schl.nt-1))))';
  end
 
  for it=1:schl.nt    
   phi=rhs3*phi;
  end
 
  %--------------------------------------------
  % Computes diagnotics
  %--------------------------------------------
  trc.trunc(trc.ind(1),trc.ind(2))=abs(psi2(4)-psi1(4))'/schl.dtl; %/8.-1; 
  trc.log2trunc(trc.ind(1),trc.ind(2))=log2(trc.trunc(trc.ind(1),trc.ind(2)));
  
  trc.conv(trc.ind(1),trc.ind(2))    =norm(psi3(2:end-1)'-phi(2:end-1));
  trc.log2conv(trc.ind(1),trc.ind(2))=log2(trc.conv(trc.ind(1),trc.ind(2)));
  
  trc.nrj(trc.ind(1),trc.ind(2))    =norm(phi(2:end-1))^2/length(phi-2);
  trc.log2nrj(trc.ind(1),trc.ind(2))=log2(trc.nrj(trc.ind(1),trc.ind(2)));
  
 if ifl_plt==1
  %--------------------------------------------
  % Plots for tests
  %--------------------------------------------
  figure(6)
  %subplot(trc.ind_max(2),1,trc.ind(2))
  hold off
  plot((0:schl.nl(iv)-1)*schl.dx,real(phi(1:schl.nl(iv))),'b')
  %plot((0:schl.nl(iv)-1)*schl.dx,real(psi(1:schl.nl(iv))),'b')
  hold on
  plot((0:schl.nl(iv)-1)*schl.dx,real(phi(1:schl.nl(iv))),'bo')
  plot((0:schl.nl(iv)-1)*schl.dx,real(psi3(1:schl.nl(iv))),'r')
  plot((0:schl.nl(iv)-1)*schl.dx,real(psi3(1:schl.nl(iv))),'r*')
  %title([ '\Deltat=' num2str(schl.dt) 's'])  
 end
  
end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Space-time loops
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
h3=figure(ip);subplot(1,1,1);

set(h3,'Name','Matrix Space-Time Properties (Figure 2a)')
set(h3,'NumberTitle','off')
set(h3,'units','normalized')
if iflag == 2
   set(h3,'Position',sch.figpos1d(4).ij0)
elseif flag == 3
   set(h3,'Position',sch.figpos2d(4).ij0)
elseif flag == 4
   set(h3,'Position',sch.figpossw(4).ij0)
end

trc.n1t=round(length(trc.log2dt(end,:))/3);
trc.n2t=round(length(trc.log2dt(end,:))*2/3);

trc.n1x=round(length(trc.log2dx(:,end))/3);
trc.n2x=round(length(trc.log2dx(:,end))*2/3);


qqt=polyfit(trc.log2dt(end,trc.n1t:trc.n2t),trc.log2trunc(end,trc.n1t:trc.n2t),1);
qqx=polyfit(trc.log2dx(trc.n1x:trc.n2x,end),trc.log2trunc(trc.n1x:trc.n2x,end),1);

subplot(2,4,4)
hold off
plot(trc.log2dt(end,1:end),trc.log2trunc(end,1:end),'+-')
hold on
plot(trc.log2dt(end,trc.n1t:trc.n2t),qqt(1)*trc.log2dt(end,trc.n1t:trc.n2t)+qqt(2),'ro')
title(['(at \Deltax_m_i_n) Slope = ' num2str(real(qqt(1)),2)])
xlabel('\Deltat (Log2)')
ylabel('Truncature (Log2)')

subplot(2,4,8)
hold off
plot(trc.log2dx(1:end,end),trc.log2trunc(1:end,end),'+-')
hold on
plot(trc.log2dx(trc.n1x:trc.n2x,end),qqx(1)*trc.log2dx(trc.n1x:trc.n2x,end)+qqx(2),'ro')
title(['(at \Deltat_m_i_n) Slope= ' num2str(real(qqt(1)),2)])
xlabel('\Deltax (Log2)')
ylabel('Truncature (Log2)')

%--------------------------------------------
% Slope
%--------------------------------------------
%trc.poly=polyfit(trc.log2dt(end,1:end),trc.log2trunc(end,1:end),1);


%title(['dx=' num2str(trc.dx(end,end)) ' (' num2str(trc.poly(1)) ')'])
%subplot(2,1,2)
%title(['dt=' num2str(trc.dt(end,end)) ' (' num2str(trc.poly(1)) ')'])

if trc.ns > 1 & trc.nt > 1
%--------------------------------------------
% (...)
%--------------------------------------------
figure(ip)

subplot(2,4,1)
surfc(trc.log2dx,trc.log2dt,trc.log2trunc(:,:));
xlabel('\Deltax (Log2)')
ylabel('\Deltat (Log2)')
zlabel('Truncature (Log2)')
subplot(2,4,2)
surfc(trc.log2dx,trc.log2dt,trc.log2conv(:,:));
xlabel('\Deltax (Log2)')
ylabel('\Deltat (Log2)')
zlabel('Convergence (Log2)')
subplot(2,4,5)
%surfc(trc.log2dx,trc.log2dt,trc.log2nrj(:,:));
surfc(trc.log2dx,trc.log2dt,trc.nrj(:,:));
xlabel('\Deltax (Log2)')
ylabel('\Deltat (Log2)')
zlabel('Energy')
subplot(2,4,6)
surfc(trc.log2dx,trc.log2dt,trc.log2eig(:,:));
xlabel('\Deltax (Log2)')
ylabel('\Deltat (Log2)')
zlabel('Eigenvalue (Log2)')

subplot(2,4,3)
hold off
surfc(trc.log2dx,trc.log2dt,log2(trc.cfl));
xlabel('\Deltax (Log2)')
ylabel('\Deltat (Log2)')
zlabel('CFL (Log2)')


end
end
