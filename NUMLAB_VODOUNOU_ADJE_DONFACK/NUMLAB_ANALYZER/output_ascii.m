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

 function output_ascii (strg,peq,sch)
    
  if sch.output == 1
     disp(' ')
     disp('----- MATLAB Numerical Analyzer -----')
     disp(['       ' strg])
     disp(['       '])
     disp(['nv = ' num2str(sch.nv)])
     disp(' ')
     for iv = 1 : sch.nv
         if sch.nv > 1
         disp(['===> iv = ' num2str(iv)])
         end
         disp(' ')
         disp(['Schemes '])
         if ~strcmpi(sch.type(iv).time,'--')
         disp(['  Time Stepping    : ' num2str(sch.type(iv).time)])
         end
         if ~strcmpi(sch.type (iv).syst,'--')
         disp(['        Syst       : ' num2str(sch.type(iv).syst)])
         end
         if ~strcmpi(sch.type(iv).space,'--') 
         disp(['  Advection Scheme : ' num2str(sch.type(iv).space)])
         end
         if ~strcmpi(sch.type(iv).diff,'--') 
         disp(['  Diffusion Scheme : ' num2str(sch.type(iv).diff)])
         end
         if ~strcmpi(sch.type(iv).div,'--') 
         disp(['        Divergence : ' num2str(sch.type(iv).div)])
         end
         if ~strcmpi(sch.type(iv).cor,'--') 
         disp(['          Coriolis : ' num2str(sch.type(iv).cor)])
         end
         if ~strcmpi(sch.type(iv).grad,'--') 
         disp([' Pressure Gradient : ' num2str(sch.type(iv).grad)])
         end
         disp(' ')
         disp(['Num. Parameters '])
         if strcmpi(sch.type(iv).time,'LF') 
         disp(['  Asselin Coef.    : ' num2str(sch.gamma(iv))])
         end
         disp(['         Diff Coef : ' num2str(sch.diff (iv).x)])
         disp(' ')
         disp(['Time '])
         disp(['                dt : ' num2str(sch.dt)])
         disp(['                nt : ' num2str(sch.nt)])
         disp(' ')
         disp(['Grid '])
         disp(['                dx : ' num2str(sch.dx)])
         disp(['                nx : ' num2str(sch.nx(iv))])
         disp(['                U  : ' num2str(peq.U)])
         disp(' ')
     end
     disp('----- MATLAB Numerical Analyzer -----')
  end
 
 end