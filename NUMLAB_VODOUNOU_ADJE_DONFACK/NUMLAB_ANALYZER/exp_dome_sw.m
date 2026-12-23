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

function conf_dome_sw(ip,peq,mat,sch)


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

sch.nt=100000;
conf.rgauss=4*sch.dx;
conf.res=4;
conf.amp=0.01;
conf.ntplot=1000;

iv=sch.press;

y0=sparse(sch.nlt_tot,1);

ifl_spike=false;

if ifl_spike
    
 y0(sch.nlt(1)+sch.nlt(2)+sch.ijk2l(iv).l(floor(sch.nx(iv)/2),floor(sch.ny(iv)/2),1))=conf.amp;
 if sch.ntstp(3) == 2
  y0(sch.nlt(1)+sch.nlt(2)+sch.nl(3)+sch.ijk2l(iv).l(floor(sch.nx(iv)/2),floor(sch.ny(iv)/2),1))=conf.amp;
 end
 
 
else
 ks=1;
 l0=sch.ijk2l(iv).l(floor(sch.nx(iv)/2),floor(sch.ny(iv)/2),1);
 i0=floor(sch.nx(iv)/2);
 j0=floor(sch.ny(iv)/2);
 for is=1:sch.nx(iv)
 for js=1:sch.ny(iv)
  l=sch.ijk2l(iv).l(is,js,ks);
  dist=sqrt((is-i0)^2*sch.dx^2+(js-j0)^2*sch.dy^2);
  
  y0(sch.nlt(1)+sch.nlt(2)+l)=conf.amp*conf(-dist^4/conf.rgauss^4);
  %if dist <= conf.rgauss
  %    y0(sch.nlt(1)+sch.nlt(2)+l)=conf.amp;
  %else
  %    y0(sch.nlt(1)+sch.nlt(2)+l)=-conf.amp*tanh((dist-1.5*conf.rgauss)/conf.rgauss*2);
  %end
  if sch.ntstp(3) == 2
   y0(sch.nlt(1)+sch.nlt(2)+sch.nl(3)+l)=y0(sch.nlt(1)+sch.nlt(2)+l);
  end
 end
 end
 
 if strcmpi(sch.type(iv).cor,'COR')
 for is=1:sch.nx(iv)
 for js=1:sch.ny(iv)
  l =sch.ijk2l(iv).l(is,js,ks);
  lhip1jp1=sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is+1-1,sch.nx(3))+1,mod(js+1-1,sch.ny(3))+1,ks);
  lhijp1  =sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is  -1,sch.nx(3))+1,mod(js+1-1,sch.ny(3))+1,ks);
  lhim1jp1=sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is-1-1,sch.nx(3))+1,mod(js+1-1,sch.ny(3))+1,ks);
  lhip1j  =sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is+1-1,sch.nx(3))+1,mod(js  -1,sch.ny(3))+1,ks);
  lhij    =sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is  -1,sch.nx(3))+1,mod(js  -1,sch.ny(3))+1,ks);
  lhim1j  =sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is-1-1,sch.nx(3))+1,mod(js  -1,sch.ny(3))+1,ks);
  lhip1jm1=sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is+1-1,sch.nx(3))+1,mod(js-1-1,sch.ny(3))+1,ks);
  lhijm1  =sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is  -1,sch.nx(3))+1,mod(js-1-1,sch.ny(3))+1,ks);
  lhim1jm1=sch.nlt(1)+sch.nlt(2)+sch.ijk2l(3).l(mod(is-1-1,sch.nx(3))+1,mod(js-1-1,sch.ny(3))+1,ks);
  
  y0(l           )=-0.25*peq.g/peq.f/sch.dy*( y0(lhij    )-y0(lhijm1  )...
                                             +y0(lhijp1  )-y0(lhij    )...
                                             +y0(lhim1j  )-y0(lhim1jm1)...
                                             +y0(lhim1jp1)-y0(lhim1j  )...
                                              );
  y0(sch.nlt(1)+l)= 0.25*peq.g/peq.f/sch.dx*( y0(lhip1j  )-y0(lhij    )...
                                             +y0(lhip1jm1)-y0(lhijm1  )...
                                             +y0(lhijm1  )-y0(lhim1jm1)...
                                             +y0(lhij    )-y0(lhim1j  )...
                                              );
  
  
  if sch.ntstp(3) == 2
   y0(sch.nl(1)+l)=y0(l);
   y0(sch.nlt(1)+sch.nl(2)+l)=y0(sch.nlt(1)+l);
  end
 end
 end
 end
 
end

y=y0;


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Movie plot
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%figure (ip)
%subplot(1,1,1)
%hold off
%figure (ip+1)
%subplot(1,1,1)
%hold off
%if strcmpi(sch.type(iv).div,'DIV')     
  md=sparse(sch.nlt_tot,sch.nlt_tot);                                                                   
  md(sch.nlt(1)+sch.nlt(2)+1:sch.nlt_tot  ,1:sch.nlt_tot)=md(sch.nlt(1)+sch.nlt(2)+1:sch.nlt_tot  ,1:sch.nlt_tot                      )...
                                                       +mat_div(peq,sch);
% end

%--------------------------------------------------------------------------
% Time loop
%--------------------------------------------------------------------------
for it=1:sch.nt
    
   y=mat*y;
   %pause(0.5)
   %if strcmpi(sch.type(iv).div,'DIV') 
       yd=md*y;
   %end
   
   for l=1:sch.nl(iv)
       is=sch.l2i(iv).i(l);
       js=sch.l2j(iv).j(l);
       
       l_ip1=sch.ijk2l(1).l(mod(is+1-1,sch.nx(1))+1,mod(js  -1,sch.ny(1))+1,ks);
       l_jp1=sch.ijk2l(2).l(mod(is  -1,sch.ny(2))+1,mod(js+1-1,sch.ny(2))+1,ks);
       
       yp(is,js)=y(sch.nlt(1)+sch.nlt(2)+l);
       yu(is,js)=0.5*(y(l)+y(l_ip1));
       yv(is,js)=0.5*(y(sch.nlt(1)+l)+y(sch.nlt(1)+l_jp1));
       %yv(is,js)=y(sch.nlt(1)+l);
       %if strcmpi(sch.type(iv).div,'DIV') 
         ydp(is,js)=yd(sch.nlt(1)+sch.nlt(2)+l);
       %end
       
   end
   %it
   %yu(4,4)
   %yv(4,4)
   %if 1==1
   if mod(it,conf.ntplot)==0
   
   %figure(ip+1)  
   %surfc(sch.xy(iv).x,sch.xy(iv).y,full(yp)) 
   %view(-30,50)
   
   figure(ip+2)  
   %yp(1,1)=conf.amp;
   hold off
   contourf(sch.xy(iv).x,sch.xy(iv).y,yu)
   colorbar
   hold on
   quiver(sch.xy(iv).x,sch.xy(iv).y,full(yu),0*full(yv),'w')
   
   figure(ip+3)  
   %yp(1,1)=conf.amp;
   hold off
   contourf(sch.xy(iv).x,sch.xy(iv).y,yv)
   colorbar
   hold on
   quiver(sch.xy(iv).x,sch.xy(iv).y,0*full(yu),full(yv),'w')
   
   figure(ip+4)  
   %yp(1,1)=conf.amp;
   hold off
   contourf(sch.xy(iv).x,sch.xy(iv).y,yp)
   colorbar
   hold on
   quiver(sch.xy(iv).x,sch.xy(iv).y,full(yu),full(yv),'w')
   
  % if strcmpi(sch.type(iv).div,'DIV') 
       figure(ip+5)  
       surfc(sch.xy(iv).x,sch.xy(iv).y,full(ydp)) 
       view(-30,50)
  % end
   
   %figure(ip)
   %yp(1,1)=conf.amp;
   %contourf(sch.xy(iv).x,sch.xy(iv).y,yp)
   %colorbar
   
   %subplot(1,2,2)
   
   if 1==0
   %x_ana=(0+0.01:0.01:sch.nl(iv));
   y_anap=sparse(sch.nx(iv)*conf.res,sch.ny(iv)*conf.res);
   
   %l_sp=sch.ijk2l(iv).l( floor(mod(sch.nx(iv)/2+peq.U*(it-1)*sch.dt,sch.nx(iv)))+1 ...
   %                         ,floor(mod(sch.ny(iv)/2+peq.V*(it-1)*sch.dt,sch.ny(iv)))+1 ...
   %                         ,1 );
   
   for is=1:sch.nx(iv)*conf.res
   for js=1:sch.ny(iv)*conf.res
     conf.xres(is,js)=(is-1)*sch.dx/conf.res;
     conf.yres(is,js)=(js-1)*sch.dy/conf.res;
   end
   end
   
   i_sp=floor(mod((sch.nx(iv)/2+peq.U*(it-1)*sch.dt)*conf.res,sch.nx(iv)*conf.res))+1;
   j_sp=floor(mod((sch.ny(iv)/2+peq.V*(it-1)*sch.dt)*conf.res,sch.ny(iv)*conf.res))+1;
   %y_anap(i_sp,j_sp)=1;
   
   %i_sp=floor(mod((sch.nx(iv)/2+peq.U*(it-1)*sch.dt)*conf.res,sch.nx(iv)*conf.res))+1;
   %j_sp=floor(mod((sch.ny(iv)/2+peq.V*(it-1)*sch.dt)*conf.res,sch.ny(iv)*conf.res))+1;
   %y_anap(floor((i_sp-1)/conf.res)*conf.res:floor((i_sp-1)/conf.res)*conf.res+conf.res,floor((j_sp-1)/conf.res)*conf.res:floor((j_sp-1)/conf.res)*conf.res+conf.res)=1;
   y_anap(i_sp,j_sp)=1;
   
   %y_ana(floor(mod((floor(sch.nl(iv)/2)+peq.U*(it-1)*sch.dt)*conf.res,sch.nl(iv)*conf.res)+1))=1;
   %for l=1:sch.nl(iv)
   %    is=sch.l2i(iv).i(l);
   %    js=sch.l2j(iv).j(l);
   %    y_anap(is,js)=y_ana(l);
   %end
  
   subplot(1,2,1)   
   contourf(conf.xres,conf.yres,y_anap,2)
   colorbar
   
   
   %plot(x_ana,y_ana,'ro')
   %set(gca,'YLim',[-1.5 1.5])
   %xlabel('\Deltax')
   %ylabel('Y(x,t)')
   end
   end
end

end