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
% Non -linear
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function mat_nl=mat_nl(type_nl,y,peq,sch)

 iv=sch.iv;
 mat_nl=sparse(sch.nlt_tot,sch.nlt_tot);

 nl=sch.nl(iv);
 
 if strcmpi(type_nl,'FRIC_LIN')
    mat_nl(1:sch.nl(1),1:sch.nl(1))= ...
    mat_nl(1:sch.nl(1),1:sch.nl(1))  ...
        -sch.fric;
    
    mat_nl(sch.nlt(1)+1:sch.nlt(1)+sch.nl(2),sch.nlt(1)+1:sch.nlt(1)+sch.nl(2))=...
    mat_nl(sch.nlt(1)+1:sch.nlt(1)+sch.nl(2),sch.nlt(1)+1:sch.nlt(1)+sch.nl(2)) ...
        -sch.fric;
 end
 
 if strcmpi(type_nl,'FRIC_QUAD')
    mat_nl(1:sch.nl(1),1:sch.nl(1))= ...
    mat_nl(1:sch.nl(1),1:sch.nl(1))  ...
        -sch.fric*diag(abs(y(1:sch.nl(1))));
    
    mat_nl(sch.nlt(1)+1:sch.nlt(1)+sch.nl(2),sch.nlt(1)+1:sch.nlt(1)+sch.nl(2))=...
    mat_nl(sch.nlt(1)+1:sch.nlt(1)+sch.nl(2),sch.nlt(1)+1:sch.nlt(1)+sch.nl(2)) ...
        -sch.fric*diag(y(sch.nlt(1)+1:sch.nlt(1)+sch.nl(2)));
 end
 
end