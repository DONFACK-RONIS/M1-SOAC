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

function part=particles_init(iflag,npart,part0,peq,sch)


partcolor=['r' 'b' 'g' 'y' 'k' 'm' 'c'];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% DATA
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
ipart=1;
if iflag==1
 part=part0;
end
part(ipart).ntreinit=2;

if iflag==0
 if strcmpi(sch.conf,'geostrophy1')
  part(ipart).i=8;
  part(ipart).j=6;
 else
  part(ipart).i=4;
  part(ipart).j=15;
 end
 part(ipart).k=1;
 part(ipart).is=-1;
 part(ipart).js=-1;
 
 ipart=2; 
 if strcmpi(sch.conf,'geostrophy1')
  part(ipart).i=8;
  part(ipart).j=10;
 else
  part(ipart).i=6;
  part(ipart).j=15;
 end
 part(ipart).k=1;
 part(ipart).is=+1;
 part(ipart).js=+1;
 
 ipart=3; 
 if strcmpi(sch.conf,'geostrophy1')
  part(ipart).i=10;
  part(ipart).j=8;
 else
  part(ipart).i=8;
  part(ipart).j=15;
 end
 part(ipart).k=1;
 part(ipart).is=+1;
 part(ipart).js=-1;
 
 ipart=4; 
 if strcmpi(sch.conf,'geostrophy1')
  part(ipart).i=6;
  part(ipart).j=8;
 else
  part(ipart).i=12;
  part(ipart).j=15;
 end
 part(ipart).k=1;
 part(ipart).is=-1;
 part(ipart).js=1;
 
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Position of the particles
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if iflag==0
 for ipart=1:npart
 part(ipart).M=[sch.xy(3).x(part(ipart).i,part(ipart).j) sch.xy(3).y(part(ipart).i,part(ipart).j)                      ]';
 end
end

for ipart=1:npart
  part(ipart).N=[part(ipart).M(1)+part(ipart).is*sch.dx part(ipart).M(2)                      ]';
  part(ipart).P=[part(ipart).M(1)                       part(ipart).M(2)+part(ipart).js*sch.dy]';
  part(ipart).Q=part(ipart).M+(part(ipart).N-part(ipart).M)+(part(ipart).P-part(ipart).M);
  part(ipart).color=partcolor(mod(ipart-1,7)+1);
end

end