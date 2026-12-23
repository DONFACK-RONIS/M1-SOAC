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

function conf_coriolis_sw(ip,peq,sch)


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

sch.conf='geostrophy1';
init_geostrophy1_sw
h70=figure(ip);
set(h70,'Name','SW Model: 1st Geostrophic Configuration')
set(h70,'NumberTitle','off')
set(h70,'units','normalized')
set(h70,'Position',sch.figpossw(3).ij0)
     
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Matrix reconstruction
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
mat=mat_step_sw(1,1,peq,sch);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Computes and plot solution
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

md=sparse(sch.nlt_tot,sch.nlt_tot);                                                                   
md(sch.nlt(1)+sch.nlt(2)+1:sch.nlt_tot,1:sch.nlt_tot)= ...
md(sch.nlt(1)+sch.nlt(2)+1:sch.nlt_tot  ,1:sch.nlt_tot)...
                                                   +mat_div(peq,sch);
                                               
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initializes particles
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  
npart=4;
part=0;
part=particles_init(0,npart,part,peq,sch);

%--------------------------------------------------------------------------
% PLots bathy
%--------------------------------------------------------------------------
figure(ip)
subplot(2,2,1)
surfc(sch.xy(iv).x,sch.xy(iv).y,-sch.Hpij)
set(gca,'ZLim',[-peq.H 0])
xlabel('x (m)')
ylabel('y (m)')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Main Time loop
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for it=1:sch.nt
    
   y=mat*y;
   
   if mod(it,conf.ntplot)==0
    %--------------------------------------------------------------------------
    % Diagnostics
    %--------------------------------------------------------------------------
    
    diag_plot_sw
   
   end
end

end
