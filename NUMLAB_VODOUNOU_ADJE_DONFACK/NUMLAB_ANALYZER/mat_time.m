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

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Time stepping
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function mat_time=mat_time(peq,sch)
 
 mat_time=sparse(sch.nlt(sch.iv),sch.nlt(sch.iv));
 
 nl=sch.nl(sch.iv);
 
 for l=1:nl
        
     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
     %        FW
     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
     if strcmpi(sch.type(sch.iv).time,'FW')    | strcmpi(sch.type(sch.iv).time,'BW')...
      | strcmpi(sch.type(sch.iv).time,'AB2')   | strcmpi(sch.type(sch.iv).time,'AB3')...
      | strcmpi(sch.type(sch.iv).time,'RK2')   | strcmpi(sch.type(sch.iv).time,'RK3')...
      | strcmpi(sch.type(sch.iv).time,'ABMPC') | strcmpi(sch.type(sch.iv).time,'TZ')...
      | strcmpi(sch.type(sch.iv).time,'AM2')   | strcmpi(sch.type(sch.iv).time,'AM3')
      mat_time(l,l)=mat_time(l,l)+1; 
     end
     
   
     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
     %        LF
     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
     if strcmpi(sch.type(sch.iv).time,'LF')
      mat_time(l,nl+l)=mat_time(l,nl+l)+1;
   
      %-------------------------------
      %      Asselin pour LF
      %-------------------------------
      mat_time(nl+l,   l)=mat_time(nl+l,   l)-sch.gamma(sch.iv)*2;
      mat_time(nl+l,nl+l)=mat_time(nl+l,nl+l)+sch.gamma(sch.iv);
     end
     
     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%      
     %  Changement de pas de temps     
     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
     if sch.ntstp >= 2
      mat_time(nl+l,l)=mat_time(nl+l,l)+1;
     end
     if sch.ntstp >= 3
      mat_time(2*nl+l,nl+l)=mat_time(2*nl+l,nl+l)+1;
     end
     
 end