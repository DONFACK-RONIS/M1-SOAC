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

function rhs_sw=mat_step_sw(itime,ispace,peq,sch)


 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % Initialization
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

 rhs_sw_u=sparse(sch.nlt_tot,sch.nlt_tot);
 rhs_sw_v=sparse(sch.nlt_tot,sch.nlt_tot);
 rhs_sw_h=sparse(sch.nlt_tot,sch.nlt_tot);

 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 %  U-velocity
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 
 iv=1;
 sch.iv=iv;
 sch.name(iv).name='u';
 
 rhs_sw_u(1:sch.nlt(1),1:sch.nlt(1) )= ...
 rhs_sw_u(1:sch.nlt(1),1:sch.nlt(1) )  ...
                                      +mat_step(itime,ispace,peq,sch);

 if strcmpi(sch.type(iv).grad,'GRAD') 
  rhs_sw_u(1:sch.nlt(1),1:sch.nlt_tot)= ...
  rhs_sw_u(1:sch.nlt(1),1:sch.nlt_tot)  ...
                                       +mat_grad(peq,sch);
 end
 if strcmpi(sch.type(iv).cor,'COR')
  rhs_sw_u(1:sch.nlt(1),1:sch.nlt_tot)= ...
  rhs_sw_u(1:sch.nlt(1),1:sch.nlt_tot)  ...
                                       +mat_cor (peq,sch);
 end
 
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 %  V-velocity
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 
 iv=2;
 sch.iv=iv;
 sch.name(iv).name='v';
 
 rhs_sw_v(sch.nlt(1)+1:sch.nlt(1)+sch.nlt(2),sch.nlt(1)+1:sch.nlt(1)+sch.nlt(2))= ...
 rhs_sw_v(sch.nlt(1)+1:sch.nlt(1)+sch.nlt(2),sch.nlt(1)+1:sch.nlt(1)+sch.nlt(2))  ...
                                                                                +mat_step(1,1,peq,sch);
 if strcmpi(sch.type(iv).grad,'GRAD') 
  rhs_sw_v(sch.nlt(1)+1:sch.nlt(1)+sch.nlt(2),1:sch.nlt_tot)= ...
  rhs_sw_v(sch.nlt(1)+1:sch.nlt(1)+sch.nlt(2),1:sch.nlt_tot)  ...
                                                             +mat_grad(peq,sch);
 end
 if strcmpi(sch.type(iv).cor,'COR')
  rhs_sw_v(sch.nlt(1)+1:sch.nlt(1)+sch.nlt(2),1:sch.nlt_tot)= ...
  rhs_sw_v(sch.nlt(1)+1:sch.nlt(1)+sch.nlt(2),1:sch.nlt_tot)  ...
                                                             +mat_cor(peq,sch);
 end

 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 %  h-surface elevation anomaly (pressure)
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 
 iv=3;
 sch.iv=iv;
 sch.name(iv).name='h';
 rhs_sw_h(sch.nlt(1)+sch.nlt(2)+1:sch.nlt_tot,sch.nlt(1)+sch.nlt(2)+1:sch.nlt_tot)= ...
 rhs_sw_h(sch.nlt(1)+sch.nlt(2)+1:sch.nlt_tot,sch.nlt(1)+sch.nlt(2)+1:sch.nlt_tot)  ...
                                                                                   +mat_step(itime,ispace,peq,sch);
 
 if strcmpi(sch.type(iv).div,'DIV')                                                                        
  rhs_sw_h(sch.nlt(1)+sch.nlt(2)+1:sch.nlt_tot,1:sch.nlt_tot)= ...
  rhs_sw_h(sch.nlt(1)+sch.nlt(2)+1:sch.nlt_tot,1:sch.nlt_tot)  ...
                                                              +mat_div(peq,sch);
 end

 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 %  Assembles final matrix
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 if strcmpi(sch.type(3).syst,'FWBW')
     rhs_sw_h(1:sch.nlt(1)+sch.nlt(2),1:sch.nlt(1)+sch.nlt(2))= ...
     rhs_sw_h(1:sch.nlt(1)+sch.nlt(2),1:sch.nlt(1)+sch.nlt(2))  ...
                                                               +eye(sch.nlt(1)+sch.nlt(2));
     
     rhs_sw_u(sch.nlt(1)+sch.nlt(2)+1:sch.nlt_tot,sch.nlt(1)+sch.nlt(2)+1:sch.nlt_tot)= ...
     rhs_sw_u(sch.nlt(1)+sch.nlt(2)+1:sch.nlt_tot,sch.nlt(1)+sch.nlt(2)+1:sch.nlt_tot)  ...
                                                                                       +eye(sch.nlt(3));
 
     rhs_sw=rhs_sw_h*(rhs_sw_u+rhs_sw_v);
 else
     rhs_sw=rhs_sw_h+rhs_sw_u+rhs_sw_v;
 end
 
end