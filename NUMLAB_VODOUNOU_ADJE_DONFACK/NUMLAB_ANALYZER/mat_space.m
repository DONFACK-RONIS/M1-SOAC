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
% Space differencing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function mat_space=mat_space(peq,sch)

 iv=sch.iv;
 mat_space=sparse(sch.nlt(iv),sch.nlt(iv));

 nl=sch.nl(iv);
 
 for l=1:nl
   
   dt=sch.dtl(iv);
   
   is=sch.l2i(iv).i(l);
   js=sch.l2j(iv).j(l);
   ks=sch.l2k(iv).k(l);
   
   l_ip1=sch.ijk2l(iv).l(mod(is+1-1,sch.nx(iv))+1,js,ks);
   l_im1=sch.ijk2l(iv).l(mod(is-1-1,sch.nx(iv))+1,js,ks);
   l_ip2=sch.ijk2l(iv).l(mod(is+2-1,sch.nx(iv))+1,js,ks);
   l_im2=sch.ijk2l(iv).l(mod(is-2-1,sch.nx(iv))+1,js,ks);
   
   l_jp1=sch.ijk2l(iv).l(is,mod(js+1-1,sch.ny(iv))+1,ks);
   l_jm1=sch.ijk2l(iv).l(is,mod(js-1-1,sch.ny(iv))+1,ks);
   l_jp2=sch.ijk2l(iv).l(is,mod(js+2-1,sch.ny(iv))+1,ks);
   l_jm2=sch.ijk2l(iv).l(is,mod(js-2-1,sch.ny(iv))+1,ks);
   
     
   if strcmpi(sch.type(iv).space,'0D')
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %         Schema 0D
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    mat_space(l,l)=mat_space(l,l)+dt*sch.alpha(iv);
   end
    
   if strcmpi(sch.type(iv).space,'C2')
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %         Centre (2)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    mat_space(l,l_ip1)=mat_space(l,l_ip1)-0.5*dt/sch.dx*peq.U;
    mat_space(l,l_im1)=mat_space(l,l_im1)+0.5*dt/sch.dx*peq.U;
    
    mat_space(l,l_jp1)=mat_space(l,l_jp1)-0.5*dt/sch.dx*peq.V;
    mat_space(l,l_jm1)=mat_space(l,l_jm1)+0.5*dt/sch.dx*peq.V;
   end
   
   if strcmpi(sch.type(iv).space,'C4')
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %         Centre (4)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    mat_space(l,l_ip2)=mat_space(l,l_ip2)+1/12*dt/sch.dx*peq.U;
    mat_space(l,l_ip1)=mat_space(l,l_ip1)- 2/3*dt/sch.dx*peq.U;
    mat_space(l,l_im1)=mat_space(l,l_im1)+ 2/3*dt/sch.dx*peq.U;
    mat_space(l,l_im2)=mat_space(l,l_im2)-1/12*dt/sch.dx*peq.U;
    
    mat_space(l,l_jp2)=mat_space(l,l_jp2)+1/12*dt/sch.dy*peq.V;
    mat_space(l,l_jp1)=mat_space(l,l_jp1)- 2/3*dt/sch.dy*peq.V;
    mat_space(l,l_jm1)=mat_space(l,l_jm1)+ 2/3*dt/sch.dy*peq.V;
    mat_space(l,l_jm2)=mat_space(l,l_jm2)-1/12*dt/sch.dy*peq.V;
   end
   
   if strcmpi(sch.type(iv).space,'UP1')
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %        Upstream (1)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    mat_space(l,l   )  =mat_space(l,l    )-dt/sch.dx*peq.U;
    mat_space(l,l_im1) =mat_space(l,l_im1)+dt/sch.dx*peq.U;
    
    mat_space(l,l   )  =mat_space(l,l    )-dt/sch.dy*peq.V;
    mat_space(l,l_jm1) =mat_space(l,l_jm1)+dt/sch.dy*peq.V;
   end
   
   if strcmpi(sch.type(iv).space,'UP3')
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %        Upstream (3)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    mat_space(l,l_ip1)  =mat_space(l,l_ip1)-2/6*dt/sch.dx*peq.U;
    mat_space(l,l    )  =mat_space(l,l    )-3/6*dt/sch.dx*peq.U;
    mat_space(l,l_im1)  =mat_space(l,l_im1)+6/6*dt/sch.dx*peq.U;
    mat_space(l,l_im2)  =mat_space(l,l_im2)-1/6*dt/sch.dx*peq.U;
    
    mat_space(l,l_jp1)  =mat_space(l,l_jp1)-2/6*dt/sch.dy*peq.V;
    mat_space(l,l    )  =mat_space(l,l    )-3/6*dt/sch.dy*peq.V;
    mat_space(l,l_jm1)  =mat_space(l,l_jm1)+6/6*dt/sch.dy*peq.V;
    mat_space(l,l_jm2)  =mat_space(l,l_jm2)-1/6*dt/sch.dy*peq.V;
   end
  
   
   if strcmpi(sch.type(iv).diff,'HAR') | strcmpi(sch.type(iv).diff,'HAR_LW')
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %  Diffusion (2)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if strcmpi(sch.type(iv).diff,'HAR_LW')
       sch.diff(iv).x=peq.U^2*dt/2;
       sch.diff(iv).y=peq.V^2*dt/2;
    end
    if strcmpi(sch.type(iv).time,'LF')
     mat_space(l,nl+l_ip1)  =mat_space(l,nl+l_ip1)+  sch.diff(iv).x*dt/sch.dx^2;
     mat_space(l,nl+l    )  =mat_space(l,nl+l    )-2*sch.diff(iv).x*dt/sch.dx^2;
     mat_space(l,nl+l_im1)  =mat_space(l,nl+l_im1)+  sch.diff(iv).x*dt/sch.dx^2;
     if sch.ny >1
        mat_space(l,nl+l_jp1)  =mat_space(l,nl+l_jp1)+  sch.diff(iv).y*dt/sch.dy^2;
        mat_space(l,nl+l    )  =mat_space(l,nl+l    )-2*sch.diff(iv).y*dt/sch.dy^2; 
        mat_space(l,nl+l_jm1)  =mat_space(l,nl+l_jm1)+  sch.diff(iv).y*dt/sch.dy^2;
      end
    else
     mat_space(l,l_ip1)  =mat_space(l,l_ip1)+  sch.diff(iv).x*dt/sch.dx^2;
     mat_space(l,l    )  =mat_space(l,l    )-2*sch.diff(iv).x*dt/sch.dx^2;
     mat_space(l,l_im1)  =mat_space(l,l_im1)+  sch.diff(iv).x*dt/sch.dx^2;
     if sch.ny >1  
        mat_space(l,l_jp1)  =mat_space(l,l_jp1)+  sch.diff(iv).y*dt/sch.dy^2;
        mat_space(l,l    )  =mat_space(l,l    )-2*sch.diff(iv).y*dt/sch.dy^2;
        mat_space(l,l_jm1)  =mat_space(l,l_jm1)+  sch.diff(iv).y*dt/sch.dy^2;
     end
    end
   end  
   
   if strcmpi(sch.type(iv).diff,'HAR2') | strcmpi(sch.type(iv).diff,'HAR2_UP3') 
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %  Diffusion (4)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if strcmpi(sch.type(iv).diff,'HAR2_UP3')
       sch.diff(iv).x=abs(peq.U)*sch.dx^3/12;
       sch.diff(iv).y=abs(peq.V)*sch.dy^3/12;
    end
    if strcmpi(sch.type(iv).time,'LF')
     mat_space(l,nl+l_ip2)  =mat_space(l,nl+l_ip2)-  sch.diff(iv).x*dt/sch.dx^4;
     mat_space(l,nl+l_ip1)  =mat_space(l,nl+l_ip1)+4*sch.diff(iv).x*dt/sch.dx^4;
     mat_space(l,nl+l    )  =mat_space(l,nl+l    )-6*sch.diff(iv).x*dt/sch.dx^4;
     mat_space(l,nl+l_im1)  =mat_space(l,nl+l_im1)+4*sch.diff(iv).x*dt/sch.dx^4;
     mat_space(l,nl+l_im2)  =mat_space(l,nl+l_im2)-  sch.diff(iv).x*dt/sch.dx^4;
     
     if sch.ny >1  
        mat_space(l,nl+l_jp2)  =mat_space(l,nl+l_jp2)-  sch.diff(iv).y*dt/sch.dy^4;
        mat_space(l,nl+l_jp1)  =mat_space(l,nl+l_jp1)+4*sch.diff(iv).y*dt/sch.dy^4;
        mat_space(l,nl+l    )  =mat_space(l,nl+l    )-6*sch.diff(iv).y*dt/sch.dy^4;
        mat_space(l,nl+l_jm1)  =mat_space(l,nl+l_jm1)+4*sch.diff(iv).y*dt/sch.dy^4;
        mat_space(l,nl+l_jm2)  =mat_space(l,nl+l_jm2)-  sch.diff(iv).y*dt/sch.dy^4;
     end
    else    
     mat_space(l,l_ip2)  =mat_space(l,l_ip2)-  sch.diff(iv).x*dt/sch.dx^4;
     mat_space(l,l_ip1)  =mat_space(l,l_ip1)+4*sch.diff(iv).x*dt/sch.dx^4;
     mat_space(l,l    )  =mat_space(l,l    )-6*sch.diff(iv).x*dt/sch.dx^4;
     mat_space(l,l_im1)  =mat_space(l,l_im1)+4*sch.diff(iv).x*dt/sch.dx^4;
     mat_space(l,l_im2)  =mat_space(l,l_im2)-  sch.diff(iv).x*dt/sch.dx^4;
     
     if sch.ny >1  
        mat_space(l,l_jp2)  =mat_space(l,l_jp2)-  sch.diff(iv).y*dt/sch.dy^4;
        mat_space(l,l_jp1)  =mat_space(l,l_jp1)+4*sch.diff(iv).y*dt/sch.dy^4;
        mat_space(l,l    )  =mat_space(l,l    )-6*sch.diff(iv).y*dt/sch.dy^4;
        mat_space(l,l_jm1)  =mat_space(l,l_jm1)+4*sch.diff(iv).y*dt/sch.dy^4;
        mat_space(l,l_jm2)  =mat_space(l,l_jm2)-  sch.diff(iv).y*dt/sch.dy^4;
     end
    end
   end  
   
   if strcmpi(sch.type(iv).diff,'HAR4')
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %  Diffusion (6)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
     l_ip3=sch.ijk2l(iv).l(mod(is+3-1,sch.nx(iv))+1,js,ks);
     l_im3=sch.ijk2l(iv).l(mod(is-3-1,sch.nx(iv))+1,js,ks);
     l_jp3=sch.ijk2l(iv).l(is,mod(js+3-1,sch.ny(iv))+1,ks);
     l_jm3=sch.ijk2l(iv).l(is,mod(js-3-1,sch.ny(iv))+1,ks);
    
    if strcmpi(sch.type(iv).time,'LF')
     mat_space(l,nl+l_ip3)  =mat_space(l,nl+l_ip3)+   sch.diff(iv).x*dt/sch.dx^6;
     mat_space(l,nl+l_ip2)  =mat_space(l,nl+l_ip2)- 6*sch.diff(iv).x*dt/sch.dx^6;
     mat_space(l,nl+l_ip1)  =mat_space(l,nl+l_ip1)+15*sch.diff(iv).x*dt/sch.dx^6;
     mat_space(l,nl+l    )  =mat_space(l,nl+l    )-20*sch.diff(iv).x*dt/sch.dx^6;
     mat_space(l,nl+l_im1)  =mat_space(l,nl+l_im1)+15*sch.diff(iv).x*dt/sch.dx^6;
     mat_space(l,nl+l_im2)  =mat_space(l,nl+l_im2)- 6*sch.diff(iv).x*dt/sch.dx^6;
     mat_space(l,nl+l_im3)  =mat_space(l,nl+l_im3)+   sch.diff(iv).x*dt/sch.dx^6;
     
     if sch.ny >1  
        mat_space(l,nl+l_jp3)  =mat_space(l,nl+l_jp3)+   sch.diff(iv).y*dt/sch.dy^6;
        mat_space(l,nl+l_jp2)  =mat_space(l,nl+l_jp2)- 6*sch.diff(iv).y*dt/sch.dy^6;
        mat_space(l,nl+l_jp1)  =mat_space(l,nl+l_jp1)+15*sch.diff(iv).y*dt/sch.dy^6;
        mat_space(l,nl+l    )  =mat_space(l,nl+l    )-20*sch.diff(iv).y*dt/sch.dy^6;
        mat_space(l,nl+l_jm1)  =mat_space(l,nl+l_jm1)+15*sch.diff(iv).y*dt/sch.dy^6;
        mat_space(l,nl+l_jm2)  =mat_space(l,nl+l_jm2)- 6*sch.diff(iv).y*dt/sch.dy^6;
        mat_space(l,nl+l_jm3)  =mat_space(l,nl+l_jm3)+   sch.diff(iv).y*dt/sch.dy^6;
     end
    else    
     mat_space(l,l_ip3)  =mat_space(l,l_ip3)+   sch.diff(iv).x*dt/sch.dx^6;
     mat_space(l,l_ip2)  =mat_space(l,l_ip2)- 6*sch.diff(iv).x*dt/sch.dx^6;
     mat_space(l,l_ip1)  =mat_space(l,l_ip1)+15*sch.diff(iv).x*dt/sch.dx^6;
     mat_space(l,l    )  =mat_space(l,l    )-20*sch.diff(iv).x*dt/sch.dx^6;
     mat_space(l,l_im1)  =mat_space(l,l_im1)+15*sch.diff(iv).x*dt/sch.dx^6;
     mat_space(l,l_im2)  =mat_space(l,l_im2)- 6*sch.diff(iv).x*dt/sch.dx^6;
     mat_space(l,l_im3)  =mat_space(l,l_im3)+   sch.diff(iv).x*dt/sch.dx^6;
     
     if sch.ny >1  
        mat_space(l,l_jp3)  =mat_space(l,l_jp3)+   sch.diff(iv).y*dt/sch.dy^6;
        mat_space(l,l_jp2)  =mat_space(l,l_jp2)- 6*sch.diff(iv).y*dt/sch.dy^6;
        mat_space(l,l_jp1)  =mat_space(l,l_jp1)+15*sch.diff(iv).y*dt/sch.dy^6;
        mat_space(l,l    )  =mat_space(l,l    )-20*sch.diff(iv).y*dt/sch.dy^6;
        mat_space(l,l_jm1)  =mat_space(l,l_jm1)+15*sch.diff(iv).y*dt/sch.dy^6;
        mat_space(l,l_jm2)  =mat_space(l,l_jm2)- 6*sch.diff(iv).y*dt/sch.dy^6;
        mat_space(l,l_jm3)  =mat_space(l,l_jm3)+   sch.diff(iv).y*dt/sch.dy^6;
     end
    end
   end  
   
  end 
  
 end
