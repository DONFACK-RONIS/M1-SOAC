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

function conf_geo_sw(ip,peq,sch)


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

sch.conf='geostrophy2';
init_geostrophy2_sw
h80=figure(ip);
set(h80,'Name','SW Model: 2nd Geostrophic Configuration')
set(h80,'NumberTitle','off')
set(h80,'units','normalized')
set(h80,'Position',sch.figpossw(4).ij0)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Matrix reconstruction
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
mat=mat_step_sw(1,1,peq,sch);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Computes and plot solution
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

md=sparse(sch.nlt_tot,sch.nlt_tot);                                                                   
md(sch.nlt(1)+sch.nlt(2)+1:sch.nlt_tot  ,1:sch.nlt_tot)= ...
md(sch.nlt(1)+sch.nlt(2)+1:sch.nlt_tot  ,1:sch.nlt_tot)  ...
                                           +mat_div(peq,sch);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initializes particles
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  
npart=4;
part=0;
part=particles_init(0,npart,part,peq,sch);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Main Time loop
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for it=1:sch.nt
    
   y=mat*y;
   
   y=step_nl('FRIC_NL',y,peq,sch);
   
   if mod(it,conf.ntplot)==0
    %--------------------------------------------------------------------------
    % Diagnostics
    %--------------------------------------------------------------------------
    
    diag_plot_sw
   
   end
end

end