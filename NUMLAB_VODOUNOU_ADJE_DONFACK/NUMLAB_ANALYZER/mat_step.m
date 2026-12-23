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

function mat_step=mat_step(itime,ispace,peq,sch)

 if ~exist('sch.nstage')
     sch.nstage = 0;
     sch.stage  = 0;
 end

 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % Initialization
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

 iv=sch.iv;
 mat_step=sparse(sch.nlt(iv),sch.nlt(iv));
 ass     =sparse(sch.nlt(iv),sch.nlt(iv));
 
 if itime == 1
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Time stepping
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   mat_step(1:sch.nlt(iv),1:sch.nlt(iv))=mat_step(1:sch.nlt(iv),1:sch.nlt(iv))+mat_time(peq,sch); 
   if strcmpi(sch.type(iv).time,'LF')
      ass(1:sch.nlt(iv),1:sch.nlt(iv))=ass(1:sch.nlt(iv),1:sch.nlt(iv))+mat_ass(peq,sch);   
   end
 end
 
 if ispace == 1
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % Space differencing (conflicit)
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   
   nl=sch.nl(iv);
   
   %----------------------------------------------  
   if strcmpi(sch.type(iv).time,'FW') ...
    | strcmpi(sch.type(iv).time,'LF')
   %----------------------------------------------  
       
      mat_step(1:sch.nlt(iv),1:sch.nlt(iv))=mat_step(1:sch.nlt(iv),1:sch.nlt(iv))+mat_space(peq,sch);
   
   %----------------------------------------------
   elseif strcmpi(sch.type(iv).time,'AB2')
   %----------------------------------------------
       
      space=sparse(sch.nlt(iv),sch.nlt(iv)); 
      space=mat_space(peq,sch);
      
      mat_step(1:nl,1:nl)     =mat_step(1:nl,1:nl)     +3/2*space(1:nl,1:nl);
      mat_step(1:nl,nl+1:2*nl)=mat_step(1:nl,nl+1:2*nl)-1/2*space(1:nl,1:nl);
   
   %----------------------------------------------   
   elseif strcmpi(sch.type(iv).time,'AB3')
   %----------------------------------------------    
      space=mat_space(peq,sch);
      
      mat_step(1:nl,1:nl)       =mat_step(1:nl,1:nl)       +23/12*space(1:nl,1:nl);
      mat_step(1:nl,nl+1:2*nl)  =mat_step(1:nl,nl+1:2*nl)  -16/12*space(1:nl,1:nl);
      mat_step(1:nl,2*nl+1:3*nl)=mat_step(1:nl,2*nl+1:3*nl)+ 5/12*space(1:nl,1:nl);
      
   %----------------------------------------------  
   elseif strcmpi(sch.type(iv).time,'RK2')
   %----------------------------------------------  
       
      time =mat_step(1:sch.nlt(iv),1:sch.nlt(iv)); 
      space=mat_space(peq,sch);
    
      q1=space;
      phi1=time+q1;
      q2=space*phi1-q1;
      mat_step=phi1+q2/2;  
               
   %----------------------------------------------  
   elseif strcmpi(sch.type(iv).time,'RK3')
   %----------------------------------------------  
       
      time =mat_step(1:sch.nlt(iv),1:sch.nlt(iv)); 
      space=mat_space(peq,sch);
      if sch.stage == 0
         q1=space;
         phi1=time+q1/3;
         q2=space*phi1-5/9*q1;
         phi2=phi1+15/16*q2;
         q3=space*phi2-153/128*q2;
         mat_step=phi2+8/15*q3;       
      elseif sch.stage == 1
         sch.q1=space;
         mat_step=time+sch.q1/3;
         sch.mat_step=mat_step;
      elseif  sch.stage == 2 | sch.stage ==0
         sch.q2=space*sch.mat_step-5/9*sch.q1;
         mat_step=sch.mat_step+15/16*sch.q2;
         sch.mat_step=mat_step;
      elseif  sch.stage ==3 | sch.stage ==0
         sch.q3=space*sch.mat_step-153/128*sch.q2;
         mat_step=sch.mat_step+8/15*sch.q3;
      end
      
   %----------------------------------------------  
   elseif strcmpi(sch.type(iv).time,'ABMPC')   
   %----------------------------------------------      
       
      time=mat_step(1:sch.nlt(iv),1:sch.nlt(iv)); 
      
      space   =mat_space(peq,sch);      
      space_m1=sparse(sch.nlt(iv),sch.nlt(iv));     
      space_m1(1:nl,nl+1:2*nl)=space(1:nl,1:nl);
      
      phi1 =time+(3*space-space_m1)/2;
      mat_step=time+(5*space*phi1+8*space-space_m1)/12;     
  
   %----------------------------------------------  
   elseif strcmpi(sch.type(iv).time,'BW')   
   %----------------------------------------------      
   
      imp=sparse(sch.nlt(iv),sch.nlt(iv));
      ident=eye(sch.nl(iv));
   
      time=mat_step(1:sch.nlt(iv),1:sch.nlt(iv)); 
      space=mat_space(peq,sch);   
      imp=ident-space;
   
      mat_step(1:sch.nlt(iv),1:sch.nlt(iv))=inv(imp)*mat_step(1:sch.nlt(iv),1:sch.nlt(iv));
      
   %----------------------------------------------  
   elseif strcmpi(sch.type(iv).time,'TZ')   
   %----------------------------------------------      
   
      imp=sparse(sch.nlt(iv),sch.nlt(iv));
      ident=eye(sch.nl);
   
      time=mat_step(1:sch.nlt(iv),1:sch.nlt(iv)); 
      space=mat_space(peq,sch);   
      imp=ident-0.5*space;
   
      mat_step(1:sch.nlt(iv),1:sch.nlt(iv))=mat_step(1:sch.nlt(iv),1:sch.nlt(iv))+0.5*space(1:sch.nlt(iv),1:sch.nlt(iv));
      mat_step(1:sch.nlt(iv),1:sch.nlt(iv))=inv(imp)*mat_step(1:sch.nlt(iv),1:sch.nlt(iv));   
      
   %----------------------------------------------  
   elseif strcmpi(sch.type(iv).time,'AM2')  
   %----------------------------------------------       
   
      imp=sparse(sch.nlt(iv),sch.nlt(iv));
      ident=eye(sch.nl);
   
      time=mat_step(1:sch.nlt(iv),1:sch.nlt(iv)); 
      space=mat_space(peq,sch);        
      space_m1=sparse(sch.nlt(iv),sch.nlt(iv));     
      space_m1(1:nl,nl+1:2*nl)=space(1:nl,1:nl);
      
      imp=ident-5/12*space;
   
      mat_step(1:sch.nlt(iv),1:sch.nlt(iv))=mat_step(1:sch.nlt(iv),1:sch.nlt(iv))+8/12*space   (1:sch.nlt(iv),1:sch.nlt(iv))...
                                                       -1/12*space_m1(1:sch.nlt(iv),1:sch.nlt(iv));
      mat_step(1:sch.nlt(iv),1:sch.nlt(iv))=inv(imp)*mat_step(1:sch.nlt(iv),1:sch.nlt(iv));
      
   %----------------------------------------------  
   elseif strcmpi(sch.type(iv).time,'AM3')  
   %----------------------------------------------       
   
      imp=sparse(sch.nlt(iv),sch.nlt(iv));
   
      time=mat_step(1:sch.nlt(iv),1:sch.nlt(iv)); 
      space=mat_space(peq,sch);        
      space_m1=sparse(sch.nlt(iv),sch.nlt(iv));     
      space_m1(1:nl,nl+1:2*nl)=space(1:nl,1:nl);
      space_m2=sparse(sch.nlt(iv),sch.nlt(iv));     
      space_m2(1:nl,2*nl+1:3*nl)=space(1:nl,1:nl);
      imp=speye(sch.nlt(iv),sch.nlt(iv))-9/24*space;
      
      mat_step(1:sch.nlt(iv),1:sch.nlt(iv))=mat_step(1:sch.nlt(iv),1:sch.nlt(iv))+19/24*space  (1:sch.nlt(iv),1:sch.nlt(iv))...
                                                       -5/24*space_m1(1:sch.nlt(iv),1:sch.nlt(iv))...
                                                       +1/24*space_m2(1:sch.nlt(iv),1:sch.nlt(iv));
      mat_step(1:sch.nlt(iv),1:sch.nlt(iv))=inv(imp)*mat_step(1:sch.nlt(iv),1:sch.nlt(iv));
   
   end
 end

if itime ==1 & strcmpi(sch.type(iv).time,'LF')
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%      mat_asselin filter (mat_assemblage)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   mat_step=ass*mat_step;
end



end